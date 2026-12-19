"""
In-memory position cache for eliminating HDF5 I/O bottleneck.

For bacterial genomes (1-7 Mbp), loading all positions into memory
provides 1000x speedup over repeated disk access.

Memory usage: ~4 MB for 500 primers × 1000 sites × 8 bytes
"""

import logging
import os
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from neoswga.core import position_index
from neoswga.core.background_evenness import per_strand_gap_gini
from neoswga.core.exceptions import ReferenceDataError
from neoswga.core.thermodynamics import reverse_complement


def _record_count(genome):
    """How many records a FASTA holds, or None when it cannot be read.

    Counts header lines and nothing else. `get_cached_record_boundaries` would
    answer the same question by loading the whole sequence, which is 8.5 GB of
    resident memory for hg38 and absurd for a question answerable by counting
    ">" at the start of a line.
    """
    if not genome:
        return None
    try:
        count = 0
        with open(genome, "rb") as handle:
            for line in handle:
                if line.startswith(b">"):
                    count += 1
        return count or None
    except OSError:
        return None


class MissingPositionsError(RuntimeError):
    """Raised when primers have no cached binding positions.

    Distinguishes "this primer was never indexed, so its coverage is unknown"
    from "this primer genuinely has no binding sites, so its coverage is zero".
    Both previously produced an empty array and an identical 0.0 coverage.
    """

    def __init__(self, message: str, missing: list[str] | None = None):
        super().__init__(message)
        self.missing = list(missing or [])


logger = logging.getLogger(__name__)

# Genome coordinates. int64, not int32.
#
# int32 tops out at 2,147,483,647. Human is 3.1 Gb and mouse 2.7 Gb, so for
# exactly the hosts this tool exists to discriminate against, every binding site
# past that offset saturated at the ceiling on the way out of HDF5 -- and the
# `"both"` path calls `np.unique`, which then collapsed all of them into one
# site. Measured on an M. tuberculosis-vs-hg38 run: `CACCGACGACGA` occurs 48
# times in hg38, the scan stored all 48, and the cache returned 5. Across the
# set `total_bg_sites` read 48 against a true 114.
#
# That is the same failure as the pyahocorasick 2**31 limit in CLAUDE.md's
# Known Issue #5, in a different place, with the same symptom: an undercounted
# background is indistinguishable from a specific primer set. Doubling the
# width of a position array is the cost of being able to name a coordinate in
# the genomes this tool is pointed at.
POSITION_DTYPE = np.int64


@dataclass
class BindingSite:
    """Single primer binding site"""

    position: int
    strand: str  # 'forward' or 'reverse'
    primer: str

    def __hash__(self):
        return hash((self.position, self.strand, self.primer))


class PositionCache:
    """
    In-memory cache of all primer binding positions.

    Loads all HDF5 position data once, provides O(1) lookup.
    Dramatically faster than repeated HDF5 reads.

    Example:
        cache = PositionCache(fg_prefixes, candidate_primers)
        positions = cache.get_positions('fg_prefix', 'ATCGATCG')  # Fast!
    """

    # Class-level default so an instance built with `__new__`, which several
    # tests do deliberately to exercise the merge logic without HDF5, still
    # answers the release check. Immutable, so no instance can mutate it by
    # accident; `__init__` replaces it with a real set.
    _released: set[str] = frozenset()  # type: ignore[assignment]

    def __init__(
        self,
        fname_prefixes: list[str],
        primers: list[str],
        *,
        genome_paths: list[str] | None = None,
        circular: bool | Sequence[bool] = False,
        on_missing: str = "warn",
        on_unindexed_prefix: str = "error",
    ):
        """
        Load all positions for given primers from HDF5 files.

        Args:
            fname_prefixes: List of path prefixes (e.g., ['data/ecoli'])
            primers: List of primer sequences to cache
            genome_paths: FASTA paths aligned with ``fname_prefixes``. Required
                for ``on_missing='scan'``.
            circular: Whether the genomes are circular (affects wrap-around
                matches when scanning). One bool applies to every prefix; a
                sequence aligned with ``fname_prefixes`` gives each genome its
                own geometry, which a design needs because a circular target
                (`fg_circular`) and a linear host (`bg_circular`) are the usual
                pair. A list passed where one bool was expected used to read as
                True for every genome.
            on_unindexed_prefix: What to do when `get_positions` is asked for
                a prefix this cache was not built over. ``'error'`` (default)
                raises; anything else warns once per prefix and returns empty.

                This is deliberately NOT the same knob as ``on_missing``, and
                the two defaults differ on purpose. A primer with no hits on a
                prefix that WAS indexed is a plausible measurement of zero, so
                that case warns. A prefix nobody indexed is a caller error: the
                answer is unknown, not zero. Five commands shipped conflating
                the two, each handing a background prefix to an optimizer whose
                cache held only the foreground.
            on_missing: What to do about primers with no cached positions.

                * ``'warn'`` (default) - log and carry on, preserving the
                  historical behaviour for existing callers.
                * ``'scan'`` - find them by scanning ``genome_paths`` directly.
                  This is what lets an externally-designed oligo set be
                  evaluated without a prior ``count-kmers`` run.
                * ``'error'`` - raise :class:`MissingPositionsError`.

        A primer absent from the HDF5 used to be skipped in silence, and
        :meth:`get_positions` returned an empty array rather than raising. An
        outside primer set therefore scored 0% coverage with nothing to indicate
        the number was meaningless -- which silently corrupted expand-primers,
        contract-set, rescore-set and predict-efficiency. Hence this parameter,
        and :attr:`missing_primers` below.
        """
        if on_missing not in ("warn", "scan", "error"):
            raise ValueError(f"on_missing must be 'warn', 'scan' or 'error', got {on_missing!r}")

        self.cache: dict[tuple[str, str, str], np.ndarray] = {}
        self.primers = set(primers)
        self.fname_prefixes = fname_prefixes
        # prefix -> offsets at which each FASTA record starts, read from the
        # position index. Empty for an index written before these were stored.
        self.record_starts: dict[str, list[int]] = {}
        # A set for the per-lookup check in `_check_prefix_is_indexed`, which
        # runs on every `get_positions` call.
        self._indexed_prefixes = set(fname_prefixes)
        self._warned_prefixes = set()
        self.genome_paths = genome_paths
        if isinstance(circular, bool):
            self._circular_by_prefix = {prefix: circular for prefix in fname_prefixes}
        else:
            flags = [bool(flag) for flag in circular]
            if len(flags) != len(fname_prefixes):
                raise ValueError(
                    f"circular has {len(flags)} entries but fname_prefixes has "
                    f"{len(fname_prefixes)}; give one bool, or one per prefix"
                )
            self._circular_by_prefix = dict(zip(fname_prefixes, flags, strict=True))
        # Kept for callers that read it: True only when every genome is circular.
        self.circular = all(self._circular_by_prefix.values()) if fname_prefixes else bool(circular)
        self.on_missing = on_missing
        self.on_unindexed_prefix = on_unindexed_prefix
        # (prefix, primer) pairs that produced no cached positions -- i.e. whose
        # coverage is UNKNOWN because they were never indexed.
        self.missing_primers: list[tuple[str, str]] = []
        # Primers that were scanned and genuinely have no binding sites. Their
        # zero coverage is a real result. Only populated by on_missing='scan'.
        self.zero_site_primers: list[str] = []
        # Primers `release` has dropped. Kept because an entry that once existed
        # and is now gone must not answer the way one that never existed does:
        # both hold no array, and only this set can tell them apart.
        self._released: set[str] = set()

        self._load_all_positions()
        self._resolve_missing()
        self._report_statistics()

    def _resolve_missing(self, primers: Sequence[str] | None = None) -> None:
        """Handle primers that produced no positions, per ``on_missing``.

        ``primers`` restricts the check to a subset, which is what :meth:`load`
        needs: re-deciding the whole cache on every batch would be quadratic in
        the number of batches a moving frontier draws, and would re-raise for a
        primer an earlier batch already reported.
        """
        subset = sorted(self.primers) if primers is None else sorted(set(primers))
        missing = [
            (prefix, primer)
            for prefix in self.fname_prefixes
            for primer in subset
            if (prefix, primer, "forward") not in self.cache
            and (prefix, primer, "reverse") not in self.cache
        ]
        if primers is None:
            self.missing_primers = missing
        else:
            named = set(subset)
            self.missing_primers = [
                pair for pair in self.missing_primers if pair[1] not in named
            ] + missing
        if not missing:
            return

        names = sorted({p for _, p in missing})
        summary = ", ".join(names[:5]) + (f" (+{len(names) - 5} more)" if len(names) > 5 else "")

        if self.on_missing == "scan":
            self._scan_missing_from_genomes(missing)
        elif self.on_missing == "error":
            raise MissingPositionsError(
                f"{len(names)} primer(s) have no cached binding positions: {summary}. "
                f"They are absent from the HDF5 position files for "
                f"{', '.join(self.fname_prefixes)}. Any coverage computed for them "
                f"would be 0 regardless of where they actually bind. Either run "
                f"'neoswga count-kmers' so they are indexed, or pass "
                f"genome_paths= with on_missing='scan' to find them directly.",
                missing=names,
            )
        else:
            logger.warning(
                "%d primer(s) have no cached positions and will score as zero "
                "coverage: %s. If these came from outside this pipeline, they are "
                "not in the HDF5 index -- the coverage number is meaningless, not "
                "low.",
                len(names),
                summary,
            )

    def _scan_missing_from_genomes(self, pairs: Sequence[tuple[str, str]] | None = None) -> None:
        """Find missing primers by scanning the FASTA directly.

        Uses the existing single-pass Aho-Corasick scanner in
        ``core.string_search`` rather than a bespoke matcher, so circular
        wrap-around and reverse complements are handled the same way the
        pipeline handles them everywhere else.

        ``pairs`` is the (prefix, primer) subset to resolve, defaulting to
        everything currently outstanding.
        """
        outstanding = list(self.missing_primers if pairs is None else pairs)
        if not self.genome_paths:
            raise ValueError("on_missing='scan' requires genome_paths aligned with fname_prefixes")
        if len(self.genome_paths) != len(self.fname_prefixes):
            raise ValueError(
                f"genome_paths has {len(self.genome_paths)} entries but "
                f"fname_prefixes has {len(self.fname_prefixes)}; they must align"
            )

        from neoswga.core import string_search as _ss

        zero_site: list[str] = []
        by_prefix: dict[str, list[str]] = defaultdict(list)
        for prefix, primer in outstanding:
            by_prefix[prefix].append(primer)

        for prefix, genome_path in zip(self.fname_prefixes, self.genome_paths, strict=True):
            wanted = by_prefix.get(prefix)
            if not wanted:
                continue
            logger.info(
                "Scanning %s for %d primer(s) missing from the position index",
                genome_path,
                len(wanted),
            )
            by_k: dict[int, list[str]] = defaultdict(list)
            for primer in wanted:
                by_k[len(primer)].append(primer)

            for k, primer_list in by_k.items():
                # get_all_positions_per_k scans the FORWARD strand only, so the
                # reverse complement must be queried as a separate k-mer - which
                # is exactly what string_search.get_positions does when building
                # the HDF5 index, and what _load_all_positions expects when it
                # looks up both the primer and its rc.
                #
                # Omitting it silently lost every reverse-strand binding site.
                # On the bundled plasmid example that zeroed 147 of 568
                # primer/genome counts, which would read as "this primer does
                # not bind" rather than "we only looked at one strand".
                rc_map = {p: reverse_complement(p) for p in primer_list}
                query = list({*primer_list, *rc_map.values()})
                found = _ss.get_all_positions_per_k(
                    query, genome_path, circular=self._circular_by_prefix[prefix]
                )
                for primer in primer_list:
                    fwd = found.get(primer) or []
                    rev = found.get(rc_map[primer]) or []
                    # Cache even zero-length results: having scanned, "no sites"
                    # is a KNOWN answer rather than an unknown one. That
                    # distinction is the whole point of this method.
                    self.cache[(prefix, primer, "forward")] = np.array(fwd, dtype=POSITION_DTYPE)
                    self.cache[(prefix, primer, "reverse")] = np.array(rev, dtype=POSITION_DTYPE)
                    if not fwd and not rev:
                        zero_site.append(primer)

        if zero_site:
            names = sorted(set(zero_site))
            logger.info(
                "%d primer(s) have genuinely no binding sites after scanning: %s. "
                "Zero coverage for these is a real result, not a missing index.",
                len(names),
                ", ".join(names[:5]),
            )

        # Everything requested has now been resolved one way or the other.
        resolved = set(outstanding)
        self.missing_primers = [pair for pair in self.missing_primers if pair not in resolved]
        self.zero_site_primers = sorted(set(self.zero_site_primers) | set(zero_site))

    def _load_all_positions(self, primers: Sequence[str] | None = None) -> None:
        """Single-pass load of position data, for a subset or for everything."""

        wanted = list(self.primers) if primers is None else list(primers)

        logger.info(
            f"Loading positions for {len(wanted)} primers from {len(self.fname_prefixes)} genomes..."
        )

        # Group primers by length for efficient HDF5 access
        primers_by_length = defaultdict(list)
        for primer in wanted:
            primers_by_length[len(primer)].append(primer)

        total_loaded = 0

        # Pre-compute reverse complements once (avoids redundant calls per prefix)
        rc_map = {primer: reverse_complement(primer) for primer in wanted}

        for fname_prefix in self.fname_prefixes:
            for k, primer_list in primers_by_length.items():
                hdf5_path = f"{fname_prefix}_{k}mer_positions.h5"

                if not os.path.exists(hdf5_path):
                    # Expected when scanning: there is no index yet, and that is
                    # precisely the case on_missing='scan' exists to handle.
                    if self.on_missing == "scan":
                        logger.debug(f"No position index at {hdf5_path}; will scan")
                    else:
                        logger.warning(f"HDF5 file not found: {hdf5_path}")
                    continue

                try:
                    index = position_index.open_index(hdf5_path)
                except OSError as exc:
                    # A file that exists and cannot be opened is a corrupt or
                    # truncated index. Letting the OSError out names the HDF5
                    # library rather than the artifact, and `PositionFileCorruptError`
                    # is not on the design-error path, so the command boundary
                    # could not tell it from a missing genome file.
                    raise ReferenceDataError(
                        f"position index {hdf5_path}",
                        f"cannot be opened ({exc})",
                        "Regenerate it with 'neoswga count-kmers' followed by " "'neoswga filter'.",
                    ) from exc
                with index:
                    # Where each FASTA record starts, so a coverage window can
                    # be confined to the record holding its site. Absent from
                    # indexes written before 2026-09-14, which then behave as
                    # they always did.
                    starts = index.record_starts()
                    if starts is not None:
                        self.record_starts[fname_prefix] = starts
                    # One batched read per file. The forward strand is the
                    # primer's own entry and the reverse strand is its reverse
                    # complement's; a key with no entry is left out, which is
                    # what `_resolve_missing` relies on to tell never-scanned
                    # from binds-nowhere.
                    found = index.get_many(
                        [*primer_list, *(rc_map[primer] for primer in primer_list)]
                    )
                    for primer in primer_list:
                        if primer in found:
                            self.cache[(fname_prefix, primer, "forward")] = found[primer]
                            total_loaded += 1
                        rc = rc_map[primer]
                        if rc in found:
                            # A palindrome's two strands are one entry; give
                            # each cache slot its own array all the same.
                            reverse = found[rc] if rc != primer else found[rc].copy()
                            self.cache[(fname_prefix, primer, "reverse")] = reverse
                            total_loaded += 1

        logger.info(f"Loaded {total_loaded} position arrays into memory")

    # -- a window that moves -------------------------------------------------

    def load(self, primers: Sequence[str]) -> list[str]:
        """Bring candidates the cache was not built over into it.

        The constructor takes a fixed list, which was enough while a design
        never looked past the `max_primer` shortlist. A frontier that advances
        admits candidates after the cache exists, and for those
        :meth:`get_positions` answered with an empty array: a zero that reads
        as a measurement and is not one.

        The configured ``on_missing`` policy applies to the new batch exactly
        as it applied to the original list, so a caller that asked to be told
        about an unindexed candidate is still told. A batch that cannot be
        resolved leaves the cache as it was rather than half-admitted.

        Returns the candidates actually brought in, which is the empty list
        when the cache already held all of them.
        """
        fresh = [
            primer
            for primer in dict.fromkeys(str(p) for p in primers)
            if primer not in self.primers
        ]
        if not fresh:
            return []

        self.primers.update(fresh)
        self._released.difference_update(fresh)
        # `get_positions(..., 'both')` memoizes a result for any primer it is
        # asked about, including the empty one it returns for a primer this
        # cache does not hold. That memo outlives the load unless it is dropped
        # here, so a candidate admitted by the frontier would keep answering
        # with the zero it gave before its positions arrived.
        for primer in fresh:
            for prefix in self.fname_prefixes:
                self.cache.pop((prefix, primer, "both"), None)
        try:
            self._load_all_positions(fresh)
            self._resolve_missing(fresh)
        except Exception:
            self.primers.difference_update(fresh)
            named = set(fresh)
            self.missing_primers = [pair for pair in self.missing_primers if pair[1] not in named]
            raise
        return fresh

    def release(self, primers: Sequence[str]) -> list[str]:
        """Drop candidates the search has moved past.

        A frontier that only ever grows is not a frontier. The Wolbachia
        background index is 443 MB over the full retained inventory, so a
        window that accumulates it defeats the point of bounding the window.

        A released candidate is remembered as released. Its arrays are gone
        either way, and without that record :meth:`get_positions` would answer
        for it the way it answers for a candidate that binds nowhere, which is
        the confusion this whole method exists downstream of.

        Returns the candidates actually dropped.
        """
        gone: list[str] = []
        for primer in dict.fromkeys(str(p) for p in primers):
            if primer not in self.primers:
                continue
            for prefix in self.fname_prefixes:
                for strand in ("forward", "reverse", "both"):
                    self.cache.pop((prefix, primer, strand), None)
            self.primers.discard(primer)
            self._released.add(primer)
            gone.append(primer)
        if gone:
            named = set(gone)
            self.missing_primers = [pair for pair in self.missing_primers if pair[1] not in named]
            self.zero_site_primers = [p for p in self.zero_site_primers if p not in named]
        return gone

    def has_entry(self, fname_prefix: str, primer: str) -> bool:
        """Whether this cache holds an ANSWER for a primer on a prefix.

        Not whether the answer is non-zero. A primer indexed against a host it
        binds nowhere has an entry and a coverage of zero, and that zero is a
        result; a primer with no entry has no result at all. Callers that
        conflated the two read the second as the first -- Known Issues 5, 6
        and 13, and the hit-count predicate `ensure_positions` used to carry.

        The memoized ``'both'`` key is deliberately not consulted:
        :meth:`get_positions` writes one for any primer it is asked about,
        including an empty one for a primer that was never loaded.
        """
        return (fname_prefix, primer, "forward") in self.cache or (
            fname_prefix,
            primer,
            "reverse",
        ) in self.cache

    def require_entries(self, primers: Sequence[str]) -> None:
        """Refuse a batch this cache cannot answer for on every reference.

        Loads what it does not hold, then checks. The check is per prefix and
        on entry presence, not on hit count: a candidate with foreground sites
        and no background entry has UNKNOWN specificity, and the number a
        design would compute for it is a zero that reads as perfect. A
        candidate indexed on every reference with no sites on one of them is
        fine, and its zero is a result.

        One rule in one place, because both the inventory provider and a
        `--candidates` list need it and two copies would drift.
        """
        wanted = [str(primer) for primer in primers]
        self.load(wanted)
        unindexed = {
            primer: [prefix for prefix in self.fname_prefixes if not self.has_entry(prefix, primer)]
            for primer in wanted
        }
        unindexed = {primer: absent for primer, absent in unindexed.items() if absent}
        if not unindexed:
            return
        first = sorted(unindexed)[0]
        raise MissingPositionsError(
            f"{len(unindexed)} candidate(s) have no position data on every reference "
            f"this design scores against ({first} is missing from "
            f"{', '.join(unindexed[first])}). Coverage or specificity computed for "
            f"them would be a zero rather than a measurement. Run 'neoswga filter' "
            f"with candidate_retention='all_qc' so every eligible candidate is "
            f"indexed against both references, or design over a pool that is.",
            missing=sorted(unindexed),
        )

    def _check_prefix_is_indexed(self, fname_prefix: str) -> None:
        """Refuse a lookup on a prefix this cache never loaded.

        `_resolve_missing` iterates `self.fname_prefixes`, so its policy could
        never fire for a prefix outside that list: the keys simply are not
        there and every lookup returned an empty array. Audit finding recorded
        in the pipeline roadmap as "expand-primers scores every candidate as if
        the host genome were empty"; five call sites had that shape.
        """
        if fname_prefix in self._indexed_prefixes:
            return
        if self.on_unindexed_prefix != "error":
            if fname_prefix not in self._warned_prefixes:
                self._warned_prefixes.add(fname_prefix)
                logger.warning(
                    "Positions requested for prefix %r, which this cache was not "
                    "built over (it holds %s). Every lookup will read zero, which "
                    "is not a measurement.",
                    fname_prefix,
                    ", ".join(sorted(self._indexed_prefixes)) or "nothing",
                )
            return
        raise MissingPositionsError(
            f"Positions requested for prefix {fname_prefix!r}, which this cache was "
            f"not built over. It holds "
            f"{', '.join(sorted(self._indexed_prefixes)) or 'nothing'}. Every lookup "
            f"would read zero, which is indistinguishable from a primer that "
            f"genuinely binds nowhere. Build the cache over this prefix, or pass "
            f"on_missing='warn' if a zero really is the intended answer.",
            missing=[fname_prefix],
        )

    def require_record_metadata(self, fname_prefixes: Sequence[str], genomes=None) -> None:
        """Refuse an index a new design cannot be scored against.

        Record starts were added to the position index on 2026-09-14, so that
        coverage windows stop at contig edges and k-mers are not matched across
        the joins between FASTA records. An index written before that carries no
        record geometry and looks complete: windows silently reach across
        contigs again, which on a draft assembly inflates coverage throughout.

        Called before a NEW design, not before reading. `report-pool` renders a
        saved plan without opening an index, and a historical report describes
        what was computed at the time; refusing to display it would not make it
        more accurate.

        Raises:
            ValueError: naming every prefix that needs regenerating, together
                with the command that does it. All of them at once, so a user
                does not discover them one run at a time.
        """
        import os

        lengths = sorted({len(p) for p in self.primers}) or [12]
        genomes = dict(genomes or {})
        stale = []
        for prefix in fname_prefixes:
            paths = [f"{prefix}_{k}mer_positions.h5" for k in lengths]
            existing = [path for path in paths if os.path.exists(path)]
            if not existing:
                stale.append((prefix, "no position index"))
                continue
            reason = self._index_defect(existing, prefix, genomes.get(prefix))
            if reason:
                stale.append((prefix, reason))

        if not stale:
            return
        detail = "; ".join(f"{prefix} ({why})" for prefix, why in stale)
        raise ReferenceDataError(
            "position index",
            f"these indexes cannot be used for a new pool design: {detail}. An "
            f"index that predates record-aware geometry lets coverage windows "
            f"cross FASTA record boundaries, and one built from a different "
            f"reference describes a genome this design is not targeting. Either "
            f"way the coverage reported would not be about what was asked for",
            "Regenerate with 'neoswga count-kmers -j params.json' followed by "
            "'neoswga filter -j params.json'. Reading an existing saved report "
            "does not require this.",
        )

    def _index_defect(self, paths: Sequence[str], prefix: str, genome=None):
        """Why this prefix's index cannot be scored against, or None.

        Four separable defects, kept separate because the remedies differ and
        because a message naming the wrong one sends the user to the wrong
        command. The digest check is the one a passing suite is least likely to
        catch on its own: a stale index is structurally perfect and simply
        describes another sequence.
        """
        from .string_search import INDEX_FORMAT_VERSION

        for path in paths:
            try:
                with position_index.open_index(path) as index:
                    attrs = index.attrs
            except OSError:
                return "unreadable or corrupt"

            version = attrs.get("index_format_version")
            if version is not None and int(version) < INDEX_FORMAT_VERSION:
                # Version 2 fixed a scanner that stored k-mers spanning the
                # join between two FASTA records. A reference with at most one
                # record has no joins, so both scanners necessarily agreed and
                # a version 1 index of it is correct. Refusing it anyway would
                # force every plasmid and every complete bacterial genome to be
                # recounted for a defect that cannot have touched them.
                if len(self.get_record_starts(prefix) or []) > 1:
                    return (
                        f"index format {int(version)}, this version writes "
                        f"{INDEX_FORMAT_VERSION}; on a multi-record reference that "
                        f"format could store sites spanning a record join"
                    )

            if genome is None:
                continue
            recorded = attrs.get("reference_digest")
            if recorded is None:
                # Unknown, which is not the same as matching. An index written
                # before the digest existed cannot be vouched for, and the one
                # recount it costs is cheaper than a design scored against the
                # wrong genome.
                return "no recorded reference digest to compare"
            from neoswga.core import kmer_counter

            try:
                expected = kmer_counter.genome_fingerprint(str(genome))
            except OSError:
                return f"reference {genome} cannot be read to check the index against"
            if str(recorded) != str(expected):
                return "built from a different reference"

        if not self.get_record_starts(prefix):
            # No geometry recorded. That only matters when the reference has
            # joins for a window to cross: a single-record reference has none,
            # so confining a window to "its record" and not confining it are
            # the same operation, and refusing it would force a recount for a
            # defect that cannot apply.
            #
            # The shipped Wolbachia example is exactly this case. Its wMel
            # index carries no record starts and wMel is one record, while its
            # Drosophila index carries none and Drosophila has 1,870 -- so the
            # first is usable and the second is not, and a rule that cannot
            # tell them apart either blocks a valid design or admits an
            # inflated coverage figure.
            records = _record_count(genome)
            if records is not None and records > 1:
                return f"no record geometry, and the reference holds {records} records"
            # One record, or no genome to ask. A single-record reference needs
            # no geometry, and without the genome this layer cannot tell the
            # two apart -- so the question moves to `reference_check`, which
            # runs against the resolved request and therefore knows which
            # genome each prefix belongs to. Deciding it here would mean
            # reading `parameter.fg_genomes` and pairing it with the prefixes
            # this call was GIVEN, which is the defect that made a design
            # refuse its own index under `pytest -n 8`.
            return None
        return None

    def get_record_starts(self, fname_prefix: str) -> list[int]:
        """Offsets at which each FASTA record begins, for one prefix.

        Empty when the index predates these being stored, in which case the
        coverage helpers behave as they did: windows are not confined to a
        record. See `coverage._mark_window`.
        """
        return self.record_starts.get(fname_prefix, [])

    def get_positions(self, fname_prefix: str, primer: str, strand: str = "both") -> np.ndarray:
        """
        Get positions for a primer. O(1) lookup.

        Args:
            fname_prefix: Genome identifier
            primer: Primer sequence
            strand: 'forward', 'reverse', or 'both'

        Returns:
            Array of positions. Empty when this cache indexed `fname_prefix`
            but holds no hits for `primer` there -- that is a measurement of
            zero.

        Raises:
            MissingPositionsError: when `fname_prefix` is not one this cache
                was built over, unless `on_missing='warn'`. An empty result for
                a prefix nobody indexed is not a measurement, and returning it
                silently is what let five commands score every candidate as if
                the host genome were empty. This is the same distinction
                `_resolve_missing` already draws for primers, extended to the
                prefix, and it uses the same `on_missing` knob rather than a
                second mechanism.
        """
        self._check_prefix_is_indexed(fname_prefix)
        # Guarded by the truthiness test so a cache that never releases pays
        # nothing: this is the hottest method in the package.
        if self._released and primer in self._released:
            raise MissingPositionsError(
                f"Positions for {primer} were released from this cache and have not "
                f"been loaded again, so the answer here is unknown rather than zero. "
                f"Call load([{primer!r}]) before scoring it.",
                missing=[primer],
            )

        if strand == "both":
            key = (fname_prefix, primer, "both")
            cached = self.cache.get(key)
            if cached is not None:
                return cached
            fw = self.cache.get(
                (fname_prefix, primer, "forward"), np.array([], dtype=POSITION_DTYPE)
            )
            rv = self.cache.get(
                (fname_prefix, primer, "reverse"), np.array([], dtype=POSITION_DTYPE)
            )
            # For a palindromic (self-reverse-complementary) primer the same
            # genome position appears under both the forward key and the reverse
            # (== forward) key; np.unique dedups so the site is not double-counted
            # in total_fg_sites / selectivity. np.unique also returns a sorted
            # array, which downstream consumers tolerate.
            combined = np.unique(np.concatenate([fw, rv]))
            self.cache[key] = combined
            return combined
        if strand not in ("forward", "reverse"):
            # Three strand vocabularies exist in this codebase: this one,
            # '+'/'-' (strand_bias_analyzer, BED) and sign-encoded positions
            # (amplicon_network). Passing the wrong one used to fall through to
            # `cache.get(...)` and return an empty array -- a confident zero
            # that is indistinguishable from "this primer binds nowhere".
            #
            # CLAUDE.md warns about it in prose; this makes it an error instead.
            # Use `strand_conventions.to_cache_strand` to translate.
            raise ValueError(
                f"Unknown strand {strand!r}. PositionCache uses 'forward', "
                f"'reverse' or 'both' (not '+'/'-'). See "
                f"neoswga.core.strand_conventions.to_cache_strand."
            )

        return self.cache.get((fname_prefix, primer, strand), np.array([], dtype=POSITION_DTYPE))

    def get_all_positions(
        self, fname_prefix: str, primers: list[str]
    ) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """
        Get positions for multiple primers (batched).

        Returns:
            Dict mapping primer -> (forward_positions, reverse_positions)
        """
        result = {}
        for primer in primers:
            fw = self.get_positions(fname_prefix, primer, "forward")
            rv = self.get_positions(fname_prefix, primer, "reverse")
            result[primer] = (fw, rv)
        return result

    def compute_coverage_vectorized(
        self, fname_prefix: str, primers: list[str], genome_length: int
    ) -> np.ndarray:
        """
        Compute coverage array for primer set (vectorized, fast).

        Args:
            fname_prefix: Genome identifier
            primers: List of primers
            genome_length: Length of genome

        Returns:
            Boolean array of length genome_length (True = covered)
        """
        coverage = np.zeros(genome_length, dtype=bool)

        for primer in primers:
            positions = self.get_positions(fname_prefix, primer, "both")
            if len(positions) > 0:
                # Clip positions to genome bounds
                valid_positions = positions[positions < genome_length]
                coverage[valid_positions] = True

        return coverage

    # `compute_coverage_with_extension` was removed — it was uncalled
    # across the codebase and shipped a stale 70000 bp processivity
    # default that conflicted with the per-primer-reach semantics used
    # elsewhere. Callers wanting per-prefix coverage should use
    # `coverage.compute_per_prefix_coverage` with an explicit `extension`
    # kwarg from `coverage.polymerase_extension_reach`.

    def compute_statistics(
        self, fname_prefix: str, primers: list[str], genome_length: int
    ) -> dict[str, float]:
        """
        Compute coverage statistics efficiently.

        Returns:
            Dictionary with coverage metrics
        """
        coverage = self.compute_coverage_vectorized(fname_prefix, primers, genome_length)

        # Find gaps
        gap_sizes = self._find_gap_sizes(coverage)

        return {
            "coverage_fraction": np.sum(coverage) / genome_length,
            "num_covered_bases": int(np.sum(coverage)),
            "num_gaps": len(gap_sizes),
            "mean_gap_size": np.mean(gap_sizes) if len(gap_sizes) > 0 else 0,
            "max_gap_size": np.max(gap_sizes) if len(gap_sizes) > 0 else 0,
            "gap_gini": self._gini_coefficient(gap_sizes) if len(gap_sizes) > 1 else 0,
            "gap_entropy": self.compute_gap_entropy(fname_prefix, primers, genome_length),
        }

    def compute_gap_entropy(
        self, fname_prefix: str, primers: list[str], genome_length: int, num_bins: int = 50
    ) -> float:
        """Compute Shannon entropy of gap size distribution.

        Entropy measures the information content of the gap distribution.
        Higher entropy indicates more diverse gap sizes; lower entropy
        indicates more uniform spacing. Complements the Gini coefficient
        by capturing distributional shape rather than inequality alone.

        Args:
            fname_prefix: Genome identifier.
            primers: List of primer sequences.
            genome_length: Length of genome.
            num_bins: Number of histogram bins for gap discretization.

        Returns:
            Shannon entropy in bits (0 = all gaps identical,
            higher = more varied).
        """
        from scipy.stats import entropy as scipy_entropy

        coverage = self.compute_coverage_vectorized(fname_prefix, primers, genome_length)
        gap_sizes = self._find_gap_sizes(coverage)

        if len(gap_sizes) < 2:
            return 0.0

        # Bin gap sizes into histogram and compute entropy
        counts, _ = np.histogram(gap_sizes, bins=min(num_bins, len(gap_sizes)))
        # Filter zero bins and normalize to probability distribution
        counts = counts[counts > 0]
        probs = counts / counts.sum()
        return float(scipy_entropy(probs, base=2))

    def _find_gap_sizes(self, coverage: np.ndarray) -> list[int]:
        """Find sizes of uncovered regions"""
        # Find transitions
        transitions = np.diff(coverage.astype(int))
        gap_starts = np.where(transitions == -1)[0] + 1
        gap_ends = np.where(transitions == 1)[0] + 1

        # Handle edge cases
        if not coverage[0]:
            gap_starts = np.concatenate([[0], gap_starts])
        if not coverage[-1]:
            gap_ends = np.concatenate([gap_ends, [len(coverage)]])

        gap_sizes = gap_ends - gap_starts
        return gap_sizes.tolist()

    def _gini_coefficient(self, values: list[int]) -> float:
        """Compute Gini coefficient of gap distribution"""
        if len(values) == 0:
            return 0.0

        sorted_values = np.sort(values)
        n = len(sorted_values)
        cumsum = np.cumsum(sorted_values)

        return (2.0 * np.sum((np.arange(1, n + 1)) * sorted_values)) / (n * cumsum[-1]) - (
            n + 1
        ) / n

    def compute_strand_alternation_stats(
        self,
        fname_prefix: str,
        primers: list[str],
        genome_length: int,
    ) -> dict[str, float]:
        """Compute strand alternation metrics for a primer set.

        Strand alternation measures how well forward and reverse strand
        binding sites interleave across the genome. Good interleaving is
        needed for efficient strand displacement amplification by Phi29.

        A region with only forward-strand binding amplifies linearly at
        best; exponential amplification requires primers on both strands.

        Args:
            fname_prefix: Genome identifier.
            primers: List of primer sequences.
            genome_length: Length of genome in base pairs.

        Returns:
            Dictionary with the following keys:

            - strand_alternation_gap_mean: Mean gap between consecutive
              opposite-strand binding sites.
            - strand_alternation_gap_max: Maximum such gap (worst region).
            - strand_alternation_score: Fraction of adjacent site pairs
              that alternate strands (1.0 = perfect alternation).
            - strand_coverage_ratio: min(fwd, rev) / max(fwd, rev) site
              count ratio (1.0 = balanced).
            - longest_same_strand_run: Longest consecutive run of sites
              on the same strand (lower is better).
            - gap_gini_per_strand: Gini index of the distances between
              CONSECUTIVE SAME-STRAND sites, computed per strand and then
              averaged over the strands that have a distance at all. `None`
              when neither strand has two sites. On a background genome this
              is swga 2.0's `off_gap_gini` and on a target its `on_gap_gini`;
              see `core/background_evenness.py` for what that model does with
              it and what this project does not.

              It is not `gap_gini` on `PrimerSetMetrics`, which pools the two
              strands and adds the leading and trailing segments. This one
              takes only the inter-site distances, which is the quantity the
              fitted model used.
        """
        # Collect all binding sites with strand labels.
        #
        # The two per-strand lists are kept as well as the labelled pool. The
        # per-strand gap evenness below is computed from exactly these
        # positions, so it costs arithmetic and not a second pass through
        # `get_positions`, which is the hottest method in the package.
        sites: list[tuple[int, str]] = []
        by_strand: dict[str, list[int]] = {"forward": [], "reverse": []}
        total_fwd = 0
        total_rev = 0

        for primer in primers:
            fwd_pos = self.get_positions(fname_prefix, primer, "forward")
            rev_pos = self.get_positions(fname_prefix, primer, "reverse")
            total_fwd += len(fwd_pos)
            total_rev += len(rev_pos)

            for pos in fwd_pos:
                sites.append((int(pos), "forward"))
                by_strand["forward"].append(int(pos))
            for pos in rev_pos:
                sites.append((int(pos), "reverse"))
                by_strand["reverse"].append(int(pos))

        if len(sites) < 2:
            # Alternation is the fraction of ADJACENT site pairs on opposite
            # strands. With fewer than two sites there is no adjacent pair, so
            # the fraction is 0/0 -- absent, not zero. A panel whose two sites
            # are both forward genuinely scores 0.0, and the two must stay
            # distinguishable: a limit on this would otherwise reject a panel
            # for a missing measurement while reporting a violated constraint,
            # which is why these are not constrainable (Known Issue 18).
            #
            # The coverage ratio is min(fwd, rev) / max(fwd, rev) and needs one
            # site, not two. A single forward site really is maximally
            # unbalanced, so 0.0 there is a measurement worth keeping; only the
            # no-sites case is undefined.
            #
            # The gaps keep the genome length. That is not a missing
            # measurement but a conservative encoding of "no convergent pair
            # anywhere", and `worst_convergent_gap` reads it that way.
            return {
                "strand_alternation_gap_mean": float(genome_length),
                "strand_alternation_gap_max": float(genome_length),
                "strand_alternation_score": None,
                "strand_coverage_ratio": 0.0 if sites else None,
                "longest_same_strand_run": len(sites),
                # One site has no distance to a next one on its own strand.
                "gap_gini_per_strand": None,
            }

        # Sort by position
        sites.sort(key=lambda x: x[0])

        # Compute gaps between consecutive opposite-strand sites
        alternation_gaps: list[int] = []
        alternations = 0
        same_strand_run = 1
        longest_run = 1

        for i in range(1, len(sites)):
            if sites[i][1] != sites[i - 1][1]:
                # Strand switch: record gap
                gap = sites[i][0] - sites[i - 1][0]
                alternation_gaps.append(gap)
                alternations += 1
                same_strand_run = 1
            else:
                same_strand_run += 1
                longest_run = max(longest_run, same_strand_run)

        alternation_score = alternations / (len(sites) - 1)

        # Strand balance ratio
        if total_fwd > 0 and total_rev > 0:
            strand_ratio = min(total_fwd, total_rev) / max(total_fwd, total_rev)
        else:
            strand_ratio = 0.0

        if alternation_gaps:
            mean_gap = float(np.mean(alternation_gaps))
            max_gap = float(max(alternation_gaps))
        else:
            mean_gap = float(genome_length)
            max_gap = float(genome_length)

        return {
            "strand_alternation_gap_mean": mean_gap,
            "strand_alternation_gap_max": max_gap,
            "strand_alternation_score": alternation_score,
            "strand_coverage_ratio": strand_ratio,
            "longest_same_strand_run": longest_run,
            "gap_gini_per_strand": per_strand_gap_gini(by_strand),
        }

    def _report_statistics(self) -> None:
        """Report cache statistics"""
        memory_bytes = sum(arr.nbytes for arr in self.cache.values())
        memory_mb = memory_bytes / 1e6

        logger.info(f"Cache statistics:")
        logger.info(f"  Entries: {len(self.cache)}")
        logger.info(f"  Memory: {memory_mb:.1f} MB")
        logger.info(f"  Primers: {len(self.primers)}")


class StreamingPositionCache:
    """
    Memory-efficient cache for very large background genomes.

    Uses memory mapping and lazy loading.
    Suitable for human genome (3 Gbp) where full cache is infeasible.
    """

    def __init__(self, fname_prefixes: list[str], primers: list[str] | None = None):
        """
        Initialize streaming cache with memory mapping.

        Args:
            fname_prefixes: HDF5 file prefixes
            primers: Optional subset to preload (if small)
        """
        self.fname_prefixes = fname_prefixes
        self.record_starts: dict[str, list[int]] = {}
        self.file_handles: dict[str, position_index.PositionIndex] = {}
        self.preloaded: dict[tuple[str, str, str], np.ndarray] = {}
        # Same policy as PositionCache, and for the same reason. Known Issue 13
        # made an unindexed prefix raise there; this class is the sibling
        # `unified_optimizer` selects on a flag, and it kept returning an empty
        # array -- indistinguishable from a primer that binds nowhere, which is
        # exactly what made the original defect invisible.
        self._indexed_prefixes = set(fname_prefixes)
        self._warned_prefixes: set = set()
        self.on_unindexed_prefix = "error"

        # Open HDF5 files in read-only mode with memory mapping.
        #
        # Discovered by glob rather than by `for k in range(6, 13)`. That range
        # covers phi29 (6-12) and nothing else: equiphi29 runs at 12-18 and bst
        # at 15-25, both shipped presets, and for those this opened no files at
        # all. Every lookup then returned an empty array, which downstream is
        # indistinguishable from a primer that does not bind -- the same
        # silent-zero failure this module has produced before.
        import glob as _glob
        import re as _re

        for prefix in fname_prefixes:
            pattern = f"{prefix}_*mer_positions.h5"
            for path in sorted(_glob.glob(pattern)):
                if not _re.fullmatch(rf"{_re.escape(prefix)}_\d+mer_positions\.h5", path):
                    continue
                self.file_handles[path] = position_index.open_index(path)

        # Preload small subset if provided
        if primers and len(primers) < 100:
            self._preload_subset(primers)

    def _preload_subset(self, primers: list[str]) -> None:
        """Preload positions for small set of primers"""
        logger.info(f"Preloading {len(primers)} primers...")

        for fname_prefix in self.fname_prefixes:
            for primer in primers:
                k = len(primer)
                path = f"{fname_prefix}_{k}mer_positions.h5"

                if path not in self.file_handles:
                    continue

                db = self.file_handles[path]

                positions = db.get(primer)
                if positions is not None:
                    self.preloaded[(fname_prefix, primer, "forward")] = positions

    def get_positions(self, fname_prefix: str, primer: str, strand: str = "both") -> np.ndarray:
        """
        Get positions (lazy loading from memory-mapped HDF5).

        Slower than PositionCache but uses less memory.
        """
        PositionCache._check_prefix_is_indexed(self, fname_prefix)

        # Check preloaded cache
        if strand != "both":
            key = (fname_prefix, primer, strand)
            if key in self.preloaded:
                return self.preloaded[key]

        # Lazy load from HDF5
        k = len(primer)
        path = f"{fname_prefix}_{k}mer_positions.h5"

        empty = np.array([], dtype=POSITION_DTYPE)
        if path not in self.file_handles:
            # An INDEXED prefix with no file at this k is a plausible zero: the
            # primer length was never scanned. The guard above has already
            # refused a prefix nobody indexed.
            return empty

        db = self.file_handles[path]

        def _read(key):
            found = db.get(key)
            return empty if found is None else found

        if strand == "both":
            # np.unique, matching PositionCache.get_positions: a palindromic
            # primer's site appears under both the forward and reverse keys and
            # would otherwise be double-counted in total_fg_sites/selectivity.
            return np.unique(np.concatenate([_read(primer), _read(reverse_complement(primer))]))
        elif strand == "forward":
            return _read(primer)
        else:  # reverse
            return _read(reverse_complement(primer))

    def close(self) -> None:
        """Close all HDF5 file handles"""
        for fh in self.file_handles.values():
            fh.close()
        self.file_handles.clear()

    def __enter__(self) -> "StreamingPositionCache":
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close()


def benchmark_cache_vs_hdf5(
    fname_prefixes: list[str], primers: list[str], iterations: int = 1000
) -> None:
    """
    Benchmark cache performance vs. direct HDF5 access.

    Demonstrates 100-1000× speedup for repeated access patterns.
    """
    import time

    # Build cache
    print("Building cache...")
    start = time.time()
    cache = PositionCache(fname_prefixes, primers)
    cache_build_time = time.time() - start
    print(f"Cache build time: {cache_build_time:.2f}s")

    # Benchmark cache access
    print(f"\nBenchmarking {iterations} cache accesses...")
    start = time.time()
    for _ in range(iterations):
        primer = np.random.choice(primers)
        positions = cache.get_positions(fname_prefixes[0], primer)
    cache_time = time.time() - start
    print(f"Cache access time: {cache_time:.4f}s ({iterations/cache_time:.0f} queries/sec)")

    # Benchmark direct HDF5 access
    print(f"\nBenchmarking {iterations} HDF5 accesses...")
    start = time.time()
    for _ in range(iterations):
        primer = np.random.choice(primers)
        k = len(primer)
        path = f"{fname_prefixes[0]}_{k}mer_positions.h5"
        with position_index.open_index(path) as db:
            positions = db.get(primer)
    hdf5_time = time.time() - start
    print(f"HDF5 access time: {hdf5_time:.4f}s ({iterations/hdf5_time:.0f} queries/sec)")

    print(f"\nSpeedup: {hdf5_time/cache_time:.1f}×")
    print(
        f"Amortization: Cache pays for itself after {cache_build_time/((hdf5_time-cache_time)/iterations):.0f} queries"
    )


if __name__ == "__main__":
    # Example usage
    import sys

    logging.basicConfig(level=logging.INFO)

    # Test with example data
    if len(sys.argv) > 1:
        fname_prefixes = [sys.argv[1]]
        test_primers = ["ATCGATCG", "GCTAGCTA", "TTAATTAA"]

        print("Testing PositionCache...")
        cache = PositionCache(fname_prefixes, test_primers)

        for primer in test_primers:
            positions = cache.get_positions(fname_prefixes[0], primer)
            print(f"{primer}: {len(positions)} sites")

        # Run benchmark if enough primers
        if len(test_primers) > 10:
            benchmark_cache_vs_hdf5(fname_prefixes, test_primers)
    else:
        print("Usage: python position_cache.py <fname_prefix>")
