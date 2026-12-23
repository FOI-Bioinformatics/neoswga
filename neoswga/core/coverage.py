"""Centralized coverage computation for optimizer post-processing and
ad-hoc rescoring CLIs.

The single `compute_per_prefix_coverage` helper consolidates the numpy-
vectorised union-of-extension-windows coverage calculation that previously
lived inline in `cli_unified.run_contract_set` and `run_rescore_set`
(Phase 12D). Extracted here so `unified_optimizer` (Phase 15A) and the
CLIs share the same code path.
"""

from __future__ import annotations

import bisect
import math
from collections.abc import Sequence

import numpy as np

from .exceptions import ModelEvaluationError, ReferenceDataError, UnsupportedModelError


def compute_per_prefix_coverage(
    cache,
    primers: Sequence[str],
    prefixes: Sequence[str],
    seq_lengths: Sequence[int],
    extension: int = 3000,
    strand: str = "both",
    circular: bool = False,
) -> tuple[float, dict[str, float]]:
    """Compute union-of-extension-windows coverage across prefixes.

    For each (primer, prefix) pair, fetch positions from the PositionCache
    and mark occupied[start:end] = True on a bool numpy array; coverage
    fraction is the sum of the occupied array divided by the genome length.

    Args:
        cache: PositionCache instance that responds to
            ``get_positions(prefix, primer, strand)``.
        primers: primer sequences to query.
        prefixes: HDF5 file prefixes (usually fg_prefixes or bg_prefixes).
        seq_lengths: genome lengths matching `prefixes` elementwise.
        extension: extension reach in bp. Default 3000 bp corresponds to
            the effective per-primer reach in a dense phi29 SWGA design
            (Clarke et al. 2017 post-hoc <5 kb inter-primer-site filter;
            Dwivedi-Yu et al. 2023 1/2-5 kbp successful-set densities).
            A position
            at ``p`` marks
            ``[max(0, p - extension), min(length, p + extension))``
            as occupied. Use :func:`polymerase_extension_reach` to pick
            a per-polymerase value; pass 70000 explicitly if you want
            the theoretical phi29 processivity upper bound (a different
            question — "could two primers connect in principle?").
        strand: 'both' / 'forward' / 'reverse'.
        circular: If True, windows that run off either end of the
            sequence wrap around to the other end. Default False matches
            linear chromosomes, fragmented assemblies, and concatenated
            multi-genome inputs. Set True for single closed-circular
            bacterial chromosomes or plasmids (passes `fg_circular` /
            `bg_circular` from params.json through to here).

    Returns:
        (aggregate_coverage, per_prefix_coverage_dict). aggregate is the
        ratio of total-bases-covered to total-bases across every prefix;
        per_prefix maps each prefix to its own coverage fraction.

        Empty inputs or an unusable cache yield ``(0.0, {})``.
    """
    if not prefixes or not seq_lengths or cache is None or not primers:
        return 0.0, {}

    per_prefix: dict[str, float] = {}
    total_cov = 0
    total_len = 0

    for prefix, length in zip(prefixes, seq_lengths, strict=True):
        if length <= 0:
            per_prefix[prefix] = 0.0
            continue
        found: list[int] = []
        for primer in primers:
            try:
                positions = cache.get_positions(prefix, primer, strand)
            except (KeyError, ValueError):
                # Genuinely-absent primer in this prefix; skip it. Do NOT
                # swallow I/O / HDF5 errors here — a systemic cache failure
                # must surface rather than silently undercount coverage.
                continue
            found.extend(int(pos) for pos in positions)

        covered = confined_covered_bases(
            found,
            length,
            extension,
            circular,
            record_starts=_record_starts_for(cache, prefix),
        )
        per_prefix[prefix] = covered / length if length else 0.0
        total_cov += covered
        total_len += length

    agg = total_cov / total_len if total_len else 0.0
    return agg, per_prefix


def confined_covered_bases(
    positions,
    total_length: int,
    extension: int,
    circular: bool,
    record_starts: Sequence[int] | None = None,
) -> int:
    """Bases a panel's sites reach, with each window confined to its own record.

    The marking half of `compute_per_prefix_coverage`, extracted on 2026-10-02 so
    `BaseOptimizer.compute_metrics` can produce the SAME per-target figure
    `evaluate-set` reports without a second pass over the position cache. One
    implementation, which is the point: `union_coverage`'s own docstring records
    that three implementations of one quantity is how this codebase has produced
    disagreeing coverage numbers before.

    `record_starts` gives the offsets at which each FASTA record begins in the
    concatenated sequence, including 0. With them the window stops at the record
    holding the site, because a polymerase extending from a site near the end of
    one contig does not continue into the next one, and the only reason it
    appeared to was that concatenation left no boundary for the window to stop
    at. That is audit finding F3 of
    `docs/validation/additives_coverage_audit_2026-09-14/`, recorded there as a
    P1 error for target coverage on fragmented or multi-chromosome references,
    and `tests/test_coverage_windows_stop_at_record_edges.py` pins the fix.

    `union_coverage` takes no `record_starts` and deliberately does not confine,
    which is why `fg_coverage` and the per-target figures are now produced by
    different functions rather than one loop. On a 500-contig 2 Mb draft with a
    site 100 bp inside each contig end the two read 0.775 and 0.9996, so a
    per-target floor compared against the unconfined figure passes a panel that
    does not meet it.

    Returns a base COUNT rather than a fraction so the caller that needs both a
    per-prefix fraction and a pooled aggregate divides once, as before.
    """
    if total_length <= 0:
        return 0
    found = [int(pos) for pos in positions or ()]
    occupied = np.zeros(total_length, dtype=bool)

    # If the window diameter equals or exceeds the genome on a circular target,
    # every position is covered by ANY SINGLE SITE -- which is why the premise
    # has to be checked. Without `found`, an empty cache took this branch and
    # reported 1.0 for a panel that binds nothing.
    if circular and 2 * extension >= total_length and found:
        occupied[:] = True
    else:
        for pos in found:
            _mark_window(occupied, pos, extension, total_length, circular, record_starts)
    return int(occupied.sum())


def marginal_coverage_curve(
    cache,
    primers: Sequence[str],
    prefixes: Sequence[str],
    seq_lengths: Sequence[int],
    extension: int = 3000,
    strand: str = "both",
    circular: bool = False,
) -> list[dict[str, float]]:
    """Cumulative coverage as the delivered primers are added, one at a time.

    Set size is the most consequential choice a user makes and nothing showed
    the shape of the return curve. `--auto-size` estimates a size from a
    closed-form coverage model without reading the candidate pool, and
    `--show-frontier` stops at 20 primers, so a design at 96 or 160 had no way
    to see where the gain flattened short of running a sweep by hand.

    This is measured on ONE delivered set, in its delivered order: entry k is
    the coverage of that set's first k primers. It is not a sweep. A prefix of
    a 160-primer set is not the set an optimizer would return if asked for 160,
    so each value is a lower bound on a re-optimization at that size. Read the
    curve for its shape, not its level.

    Cost is one pass over the positions plus one array sum per primer, on the
    foreground genome only.

    Args:
        cache: PositionCache instance responding to
            ``get_positions(prefix, primer, strand)``.
        primers: primer sequences, in the order they should be added.
        prefixes: HDF5 file prefixes, usually fg_prefixes.
        seq_lengths: genome lengths matching `prefixes` elementwise.
        extension: per-primer reach in bp. Pass the same value the run was
            selected and scored on -- :func:`resolve_coverage_reach` -- or the
            curve will not end at the reported `fg_coverage`.
        strand: 'both' / 'forward' / 'reverse'.
        circular: wrap windows that run off either end.

    Returns:
        One dict per primer with keys ``n`` (1-based count), ``primer``,
        ``coverage`` (cumulative fraction over all prefixes) and
        ``marginal_pp`` (the gain that primer added, in percentage points).
        Empty inputs yield an empty list.
    """
    if not prefixes or not seq_lengths or cache is None or not primers:
        return []

    usable = [(p, int(n)) for p, n in zip(prefixes, seq_lengths, strict=True) if int(n) > 0]
    if not usable:
        return []

    occupied = {prefix: np.zeros(length, dtype=bool) for prefix, length in usable}
    total_len = sum(length for _, length in usable)

    curve: list[dict[str, float]] = []
    previous = 0.0
    for index, primer in enumerate(primers, start=1):
        for prefix, length in usable:
            marks = occupied[prefix]
            try:
                positions = cache.get_positions(prefix, primer, strand)
            except (KeyError, ValueError):
                # Genuinely-absent primer in this prefix; skip it. Do NOT
                # swallow I/O / HDF5 errors here.
                continue
            sites = [int(pos) for pos in positions]
            if not sites:
                continue
            # Same premise as compute_per_prefix_coverage. The check used to sit
            # before the lookup and inside the per-primer loop, so the FIRST
            # primer marked the whole genome whether or not it bound anything,
            # and every later entry inherited that.
            if circular and 2 * extension >= length:
                marks[:] = True
                continue
            starts = _record_starts_for(cache, prefix)
            for pos in sites:
                _mark_window(marks, pos, extension, length, circular, record_starts=starts)

        covered = sum(int(occupied[prefix].sum()) for prefix, _ in usable)
        coverage = covered / total_len if total_len else 0.0
        curve.append(
            {
                "n": index,
                "primer": primer,
                "coverage": coverage,
                "marginal_pp": (coverage - previous) * 100.0,
            }
        )
        previous = coverage

    return curve


def _record_starts_for(cache, prefix):
    """Record offsets for a prefix, when the cache can supply them.

    `getattr` rather than a hard call: these helpers accept any cache-shaped
    object, several tests pass a stub, and an index written before record
    starts were stored has none. In both cases the window is not confined and
    behaviour is what it was.
    """
    getter = getattr(cache, "get_record_starts", None)
    if getter is None:
        # No getter at all: an index written before record starts were stored,
        # or one of the cache-shaped stubs the geometry helpers accept. The
        # window is not confined to a record and behaviour is what it was.
        return None
    try:
        return getter(prefix) or None
    except Exception as exc:
        # A getter that exists and FAILS is a different event. Losing record
        # boundaries lets a coverage window run across a record edge, so the
        # panel is credited with covering bases on a contig its site is not on.
        # That inflates coverage silently and in proportion to how fragmented
        # the reference is.
        raise ReferenceDataError(
            f"record starts for prefix '{prefix}'",
            str(exc),
            "Re-run `neoswga filter` to rebuild the position index.",
        ) from exc


def _mark_window(
    occupied: np.ndarray,
    pos: int,
    extension: int,
    length: int,
    circular: bool,
    record_starts: Sequence[int] | None = None,
) -> None:
    """Mark ``occupied[pos-extension:pos+extension]`` as True.

    On circular sequences the window wraps across the origin when it
    runs past either end. On linear sequences the window is clipped.
    Used by :func:`compute_per_prefix_coverage` and
    :meth:`base_optimizer.BaseOptimizer._compute_coverage` to keep the
    two coverage implementations in sync.

    ``record_starts`` gives the offsets at which each FASTA record begins in
    the concatenated sequence, including 0. When supplied, the window is
    confined to the record holding ``pos``: a polymerase extending from a site
    near the end of one contig does not continue into the next one, and the
    only reason it appeared to was that concatenation left no record boundary
    for the window to stop at (audit F3).

    Wrapping is suppressed when records are known, because a multi-record file
    is not one circle -- joining its last record to its first would be the same
    error in another direction. A single-record circular genome still wraps,
    since its one record spans the whole sequence.

    This is the symmetric caller of :func:`mark_span`, which holds the marking
    itself. The two are pinned equal by
    `tests/test_one_span_marking_primitive.py`.
    """
    mark_span(
        occupied,
        pos - extension,
        pos + extension,
        length,
        circular,
        record_starts=record_starts,
        anchor=pos,
    )


def mark_span(
    occupied: np.ndarray,
    start: int,
    end: int,
    length: int,
    circular: bool,
    record_starts: Sequence[int] | None = None,
    anchor: int | None = None,
) -> None:
    """Mark the half-open span ``[start, end)`` as True.

    Extracted from :func:`_mark_window` on 2026-09-23, which had a symmetric
    window baked into its signature while its body was span arithmetic
    throughout. The site position was used for exactly one thing -- deciding
    which record the span belongs to -- and a directional span, reaching one
    way from its site, had nowhere to go.

    ``anchor`` is that site, and it is separate from the span on purpose. A
    leftward span from a site near the start of a record has a ``start`` inside
    the PREVIOUS record, so confining by the span's own start would place the
    polymerase in the wrong contig. Passing no anchor means no record is
    claimed and the span is not confined, which is absence rather than a record
    of zero: a caller with no site to name, such as a gap interval, gets the
    unconfined span rather than being silently placed in the first record.

    Wrapping is suppressed when records are known, for the reason
    :func:`_mark_window` gives.
    """
    if record_starts and anchor is not None:
        index = bisect.bisect_right(record_starts, anchor) - 1
        lo = record_starts[index] if index >= 0 else 0
        hi = record_starts[index + 1] if index + 1 < len(record_starts) else length
        single_record = len(record_starts) == 1 and lo == 0 and hi == length
        if not single_record:
            clipped_start = max(lo, start)
            clipped_end = min(hi, end)
            if clipped_end > clipped_start:
                occupied[clipped_start:clipped_end] = True
            return

    if circular:
        if start < 0 and end > length:
            # Window exceeds genome from both ends; everything is covered.
            occupied[:] = True
        elif start < 0:
            occupied[0:end] = True
            occupied[length + start : length] = True
        elif end > length:
            occupied[start:length] = True
            occupied[0 : end - length] = True
        else:
            occupied[start:end] = True
    else:
        clipped_start = max(0, start)
        clipped_end = min(length, end)
        if clipped_end > clipped_start:
            occupied[clipped_start:clipped_end] = True


#: The two coverage geometries a caller may ask for. `symmetric` is what every
#: figure recorded in this repository was produced under and is the default
#: wherever this is offered.
COVERAGE_GEOMETRIES = ("symmetric", "directional")


def site_spans(forward, reverse, reach, geometry="symmetric"):
    """Where the sites of one oligo reach, as half-open spans.

    `forward` are positions where the oligo itself occurs and `reverse` are
    positions where its reverse complement occurs, both plus-strand offsets --
    which is exactly what `PositionCache` stores under those two keys.

    **`symmetric`** is the convention this package has always used:
    `[pos - reach, pos + reach)` around every distinct site, so a site is
    credited `2 * reach` bases. Positions are deduplicated, because
    `get_positions(..., "both")` returns `np.unique(...)` and a
    self-reverse-complementary oligo must not be credited twice.

    **`directional`** follows the mechanism. A primer occurring literally at
    `i` anneals to the MINUS strand there, the nascent strand is plus-sense,
    and extension runs toward increasing coordinates: `[i, i + reach)`. An
    occurrence of the reverse complement at `j` is the mirror -- the primer
    anneals to the PLUS strand and extension runs toward decreasing
    coordinates: `[j - reach, j)`. One direction per occurrence, so a forward
    and a reverse site at the same coordinate give two spans reaching opposite
    ways and are NOT deduplicated.

    The oligo's own footprint is neglected in both directions. The product from
    a forward site really covers `[i, i + oligo_length + reach)` and from a
    reverse site `[j - reach, j + oligo_length)`, so each span is short by an
    oligo length -- about 12 bp against a reach of 3,000 to 6,700, and against
    a fitted reach band 2.3 kb wide. It is neglected because
    `dominating_set_optimizer.add_primer_coverage:205-224` already neglects it
    the same way, and because `_union_coverage` pools sites across primers, so
    in a mixed-length panel there is no single oligo length to apply. One
    approximation shared beats two models differing by less than either one's
    uncertainty.

    `reach` means the same thing in both modes -- the distance from the site --
    so the directional mode credits half the bases per site that the symmetric
    one does. That is deliberate and unresolved: `docs/validation/
    2026-09-23-directional-coverage.md` records that Stage-1 set cover already
    selects directionally at this width while everything that scores a panel is
    symmetric at twice it, and that the reach value was fitted alongside the
    symmetric convention. Refitting it is what decides the width; this function
    exists so that refit can be measured rather than assumed.

    Spans may fall outside `[0, length)`. The caller clips or wraps, as
    `_mark_window` and `merged_window_intervals` already do, because only the
    caller knows whether the reference is circular.
    """
    if geometry not in COVERAGE_GEOMETRIES:
        raise ValueError(
            f"Unknown coverage geometry {geometry!r}; expected one of "
            f"{list(COVERAGE_GEOMETRIES)}"
        )
    if geometry == "symmetric":
        sites = {int(p) for p in forward} | {int(p) for p in reverse}
        return [(pos - reach, pos + reach) for pos in sorted(sites)]

    spans = [(int(i), int(i) + reach) for i in forward]
    spans += [(int(j) - reach, int(j)) for j in reverse]
    return spans


def merged_window_intervals(
    positions: Sequence[int],
    extension: int,
    length: int,
    circular: bool,
    *,
    reverse: Sequence[int] = (),
    geometry: str = "symmetric",
) -> list[tuple[int, int]]:
    """The union of one primer's binding windows, as disjoint half-open spans.

    The same geometry :func:`_mark_window` marks into a boolean array, returned
    as intervals instead. A caller that needs the union of several primers'
    windows weighted differently can then accumulate over segment boundaries
    rather than over bases, which is what
    :meth:`base_optimizer.BaseOptimizer._compute_effective_coverage` does: its
    cost stops depending on the length of the genome and starts depending on
    the number of sites, which is smaller by orders of magnitude.

    Kept next to ``_mark_window`` and tested against it, because two
    descriptions of where a window falls is how this codebase has produced
    disagreeing coverage numbers before.

    Spans are sorted, non-overlapping, and clipped to ``[0, length)``. Adjacent
    spans are merged, since ``[0, 5)`` and ``[5, 9)`` cover the same bases as
    ``[0, 9)``. ``record_starts`` is deliberately not a parameter: neither
    ``_union_coverage`` nor ``_compute_effective_coverage`` passes record starts
    to ``_mark_window`` today, so accepting them here would let a caller
    silently change what those two report.

    ``geometry`` selects where each site reaches, through :func:`site_spans`,
    and ``reverse`` supplies the sites the reverse complement occurs at.
    ``symmetric`` is the default and a caller that passes only ``positions``
    gets exactly what it always got. The clipping, wrapping and merging below
    are the same either way: they are properties of the intervals and of the
    reference, not of the geometry.
    """
    if length <= 0 or extension < 0:
        return []

    spans: list[tuple[int, int]] = []
    for start, end in site_spans(positions, reverse, extension, geometry):
        if circular:
            if start < 0 and end > length:
                # The window laps the whole molecule; nothing else can add to it.
                return [(0, length)]
            if start < 0:
                if end > 0:
                    spans.append((0, min(end, length)))
                spans.append((max(0, length + start), length))
                continue
            if end > length:
                spans.append((min(start, length), length))
                if end - length > 0:
                    spans.append((0, min(end - length, length)))
                continue
        clipped_start = max(0, start)
        clipped_end = min(length, end)
        if clipped_end > clipped_start:
            spans.append((clipped_start, clipped_end))

    if not spans:
        return []

    spans.sort()
    merged = [list(spans[0])]
    for start, end in spans[1:]:
        if start <= merged[-1][1]:
            if end > merged[-1][1]:
                merged[-1][1] = end
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def polymerase_extension_reach(
    polymerase: str,
    default: int = 3000,
    coverage_metric: str = "realistic",
) -> int:
    """Resolve the extension reach (in bp) for a polymerase.

    Phase 16 critical gap #2: distinguish two legitimate meanings of
    "extension reach":

    - ``coverage_metric='realistic'`` (default): returns the effective
      per-primer reach in a dense SWGA design (phi29 ~3 kb, equiphi29
      ~4 kb, bst ~1 kb, klenow ~1.5 kb). Use this for `fg_coverage` /
      `per_target_coverage`.

      **Where this figure comes from.** It is a DESIGN-DENSITY convention
      taken from sets with measured wet-lab success -- Clarke et al. (2017)
      filter candidates to <5 kb mean inter-primer-site spacing, Dwivedi-Yu
      et al. (2023) report successful Prevotella sets at 1/2-5 kbp densities.
      It is not a measured extension distribution, and no reading of it
      identifies a physical processivity.

      This docstring previously explained it as extension being "truncated by
      neighbouring primers' strand-displacement products". That mechanism is
      wrong, and `product_reach` in this same module says so: phi29 displaces
      a downstream product rather than being stopped by it, so spacing does
      not bound product length. The two statements contradicted each other;
      corrected 2026-09-14 (audit F2) in favour of the mechanism, leaving the
      empirical spacing convention as the actual justification for 3 kb.

      Coverage is highly sensitive to this choice. On one saved 26-oligo wMel
      panel under identical conditions the same design reads 41.3% at 1 kb,
      80.1% at 3 kb, 93.5% at 5 kb and 99.6% at 10 kb. A single figure quoted
      without its reach carries almost no information.
    - ``coverage_metric='processivity'``: returns the theoretical
      single-molecule processivity (phi29 70 kb, equiphi29 80 kb,
      bst 2 kb, klenow 10 kb). Use this when the question is graph-level
      reachability — "can primer A and B connect via one extension event
      in principle?" — not "how much genome does the set cover?".

    Prior to Phase 16 this helper returned processivity unconditionally,
    which inflated `fg_coverage` 5-20x over what the selected primer set
    can actually amplify in a dense SWGA reaction. Callers that still
    need the legacy behaviour pass ``coverage_metric='processivity'``
    explicitly.

    Args:
        polymerase: Polymerase name (phi29 / equiphi29 / bst / klenow).
        default: Fallback when the polymerase is unknown or the helper
            is unavailable. Default switched to 3000 bp (phi29 per-primer
            reach) in Phase 16; pass 70000 explicitly if the legacy
            processivity value is intended.
        coverage_metric: 'realistic' (default, Phase 16+) or 'processivity'.

    Returns:
        Extension reach in bp.
    """
    if coverage_metric not in ("processivity", "realistic"):
        raise UnsupportedModelError("coverage reach", coverage_metric, "realistic | processivity")
    try:
        if coverage_metric == "processivity":
            from .reaction_conditions import get_polymerase_processivity

            value = get_polymerase_processivity(polymerase)
        else:
            from .reaction_conditions import get_typical_amplicon_length

            value = get_typical_amplicon_length(polymerase)
    except (KeyError, LookupError, ValueError) as exc:
        # An unknown polymerase used to return `default`. Coverage scales
        # directly with reach -- the same wMel panel reads 41.3% at 1 kb and
        # 93.5% at 5 kb -- so a substituted reach silently rescales every
        # coverage figure in the report and the user has no way to see it.
        raise UnsupportedModelError(
            "polymerase reach", polymerase, "phi29 | equiphi29 | bst | klenow"
        ) from exc
    except Exception as exc:
        raise ModelEvaluationError("polymerase reach", polymerase, str(exc)) from exc

    if value is None:
        raise UnsupportedModelError(
            "polymerase reach", polymerase, "phi29 | equiphi29 | bst | klenow"
        )
    return int(value)


# Reaches at which coverage is reported alongside the one used for selection.
#
# Coverage is meaningless without the reach it was computed at, and the
# published tools do not agree on one: swga 2.0's `coverage_ratio` uses phi29's
# ~70 kb single-molecule processivity, while NeoSWGA selects on the ~3 kb
# realistic per-primer reach. The same primer set scores 0.418 at 3 kb, 0.836 at
# 10 kb and ~1.0 at 70 kb, so a bare "coverage" number cannot be compared across
# tools at all. Reporting the curve rather than one point makes the comparison
# possible without either convention having to be restated.
REPORTING_REACHES = (3000, 10000, 70000)


def product_reach(polymerase, default=10000):
    """Measured MDA product length -- the reach headline coverage is reported at.

    Distinct from the *selection* reach (`resolve_coverage_reach`), and the two
    are deliberately different because they answer different questions.

    Selection uses the design density that published successful sets have (2-5
    kb inter-primer spacing; Clarke 2017, Dwivedi-Yu 2023). Selecting at the
    physical reach instead would stop the greedy once the genome was covered at
    ~10 kb, producing designs sparser than any set with measured wet-lab
    success.

    Reporting uses what is actually amplified: unselective phi29 MDA product
    peaks near 10 kb (Dean et al. 2002 PNAS 99:5261; Picher et al. 2016 Nat
    Commun 7:13296). Reporting at the selection reach would understate coverage,
    since strand displacement means a downstream primer does not truncate
    extension -- it gets displaced -- so spacing does not bound product length.
    """
    try:
        from .registry import views as _views

        entry = _views.as_characteristics().get(str(polymerase).lower())
    except Exception as exc:
        raise ReferenceDataError(
            "polymerase registry", str(exc), "Reinstall the package; the registry ships with it."
        ) from exc

    if not entry:
        # This reach is the one headline coverage is REPORTED at, so an
        # unrecognised polymerase silently substituting 10 kb changes the
        # headline number rather than any internal one.
        raise UnsupportedModelError(
            "product reach", polymerase, ", ".join(sorted(_views.as_characteristics()))
        )
    return int(entry.get("product_length") or entry["typical_amplicon_length"])


def resolve_coverage_reach(polymerase, override=None, default=3000):
    """The reach used for set-cover selection and reported `fg_coverage`.

    `override` is `params.json`'s `coverage_reach` or `--coverage-reach`. It
    exists because the right value is an empirical property of the reaction --
    how far a primer's product actually extends before a neighbour's strand
    displacement truncates it -- and the literature the default rests on
    reports inter-primer *spacing* chosen by designers, not measured reach.
    `neoswga calibrate-reach --bam` estimates it from sequencing depth.

    Without an override this returns the polymerase's realistic per-primer
    reach, unchanged.
    """
    if override is not None:
        if not isinstance(override, (int, float)) or isinstance(override, bool):
            raise ValueError(
                f"coverage_reach must be a positive number of base pairs, got {override!r}"
            )
        if override <= 0:
            raise ValueError(f"coverage_reach must be positive, got {override}")
        return int(override)
    return polymerase_extension_reach(polymerase, default=default, coverage_metric="realistic")


def resolve_extension_reach(kwargs, verbose: bool = False) -> int:
    """The reach a run computes coverage at, resolved from kwargs and params.

    Wraps `resolve_coverage_reach` with the precedence an optimizer run needs:
    an explicit kwarg, then the `parameter` global set from params.json or
    `--coverage-reach`, then the polymerase's realistic per-primer reach.
    Extracted from `unified_optimizer.run_optimization` so the resolution sits
    beside the function it defers to.
    """
    import logging

    from . import parameter

    polymerase = kwargs.get("polymerase") or getattr(parameter, "polymerase", "phi29")
    override = kwargs.get("coverage_reach")
    if override is None:
        override = getattr(parameter, "coverage_reach", None)
    reach = resolve_coverage_reach(polymerase, override=override)
    if override is not None and verbose:
        logging.getLogger(__name__).info(
            f"Coverage reach: {reach:,} bp (explicit; polymerase default would be "
            f"used otherwise). Coverage figures are not comparable across "
            f"different reaches."
        )
    return reach


# Benchmark reference points, from the two published set-level datasets with
# wet-lab outcomes. See docs/validation/published_primer_sets.md.
#
# Dwivedi-Yu et al. (2023) PLOS Comput Biol 19:e1010137 - six Prevotella sets.
# Clarke et al. (2017) Bioinformatics 33:2071 - twelve M. tuberculosis sets.
#
# The two disagree about WHICH statistic predicts success, and that disagreement
# is the reason these are reported side by side rather than folded into one
# score. Clarke pre-filtered their primer pool for even binding, which removed
# most of the variance in evenness; density then separated their winners
# cleanly. Dwivedi-Yu did not, so evenness varied and the worst coverage hole
# separated theirs instead. Whichever property is currently limiting is the one
# that predicts, so the user needs to see all three.
BENCHMARK_MEAN_GAP_BP = (2000, 5000)  # successful published sets, both datasets
# Boundary drawn between the two successful sets (0.533, 0.552) and the four
# that failed (0.566, 0.600, 0.623, 0.638) in Dwivedi-Yu 2023. It is a cut read
# off six labelled points, NOT a measured constant - treat it as a rough
# orientation marker rather than a threshold with meaning. It also does not
# transfer: evenness did not separate winners in Clarke 2017 at all.
BENCHMARK_GINI_GOOD = 0.56


def _unknown_gap_rows():
    """Rows used when the gap statistics are absent or not finite."""
    return [
        {"label": label, "value": "unknown", "verdict": "unknown", "detail": detail}
        for label, detail in (
            ("Mean gap", "No gaps measured."),
            ("Max gap", "No gaps measured; nothing to compare against primer reach."),
            ("Gap evenness (Gini)", "No gaps measured."),
        )
    ]


def interpret_gap_metrics(mean_gap, max_gap, gap_gini, extension_reach=3000):
    """Describe gap statistics against the published benchmarks.

    Returns a list of (label, value, verdict) tuples for display. The verdicts
    reference real datasets rather than invented thresholds, and deliberately
    avoid collapsing to a single pass/fail: the two benchmarks disagree about
    which statistic matters, so the honest output shows where the set sits on
    each and lets the reader judge.

    Args:
        mean_gap: Mean distance between adjacent binding sites (bp).
        max_gap: Largest gap between binding sites (bp).
        gap_gini: Gini coefficient of the gap distribution (0 = perfectly even).
        extension_reach: Realistic per-primer reach (bp). A gap wider than twice
            this contains sequence no primer can reach.

    Returns:
        List of dicts with keys: label, value, verdict, detail.
    """

    # A failed optimization carries inf gaps (see base_optimizer.json_safe), and
    # a summary JSON round-tripped through `null` brings them back as None.
    # Neither is a measurement, so report them as such rather than rendering
    # "About inf kb of this gap sits beyond the reach of any flanking primer",
    # which read as a real figure in a real report.
    def _finite(x):
        return isinstance(x, (int, float)) and math.isfinite(x)

    if not (_finite(mean_gap) and _finite(max_gap) and _finite(gap_gini)):
        return _unknown_gap_rows()

    out = []

    lo, hi = BENCHMARK_MEAN_GAP_BP
    if mean_gap <= 0:
        verdict, detail = "unknown", "No gaps measured."
    elif mean_gap <= hi:
        verdict = "within published range"
        detail = (
            f"Successful published sets run {lo/1000:.0f}-{hi/1000:.0f} kb mean "
            f"spacing (Clarke 2017; Dwivedi-Yu 2023)."
        )
    else:
        verdict = "sparser than published sets"
        detail = (
            f"Successful published sets run {lo/1000:.0f}-{hi/1000:.0f} kb. "
            f"Density separated the winners in Clarke 2017, though not in "
            f"Dwivedi-Yu 2023."
        )
    out.append(
        {
            "label": "Mean gap",
            "value": f"{mean_gap/1000:.1f} kb",
            "verdict": verdict,
            "detail": detail,
        }
    )

    reachable = 2 * max(1, extension_reach)
    if max_gap <= 0:
        verdict, detail = "unknown", "No gaps measured."
    elif max_gap <= reachable:
        verdict = "fully reachable"
        detail = (
            f"No stretch exceeds twice the {extension_reach/1000:.0f} kb per-primer "
            f"reach, so no region is out of reach of some primer."
        )
    else:
        unreachable = max_gap - reachable
        verdict = "leaves an unreachable stretch"
        detail = (
            f"About {unreachable/1000:.1f} kb of this gap sits beyond the reach of "
            f"any flanking primer. The worst gap was the strongest predictor of "
            f"measured enrichment in Dwivedi-Yu 2023 (rho -0.83); a set can look "
            f"dense on average and still fail on one hole."
        )
    out.append(
        {
            "label": "Max gap",
            "value": f"{max_gap/1000:.1f} kb",
            "verdict": verdict,
            "detail": detail,
        }
    )

    # Gini of 0 is legitimate when there is a single gap (or perfectly regular
    # spacing) - it means "perfectly even", not "not measured". Only treat it as
    # unknown when there were no gaps to measure at all.
    if mean_gap <= 0 and max_gap <= 0:
        verdict, detail = "unknown", "No gaps measured."
    elif gap_gini <= BENCHMARK_GINI_GOOD:
        verdict = "even"
        detail = (
            f"At or below {BENCHMARK_GINI_GOOD}, the range of the two successful "
            f"sets in Dwivedi-Yu 2023 (0.533 and 0.552). That cut is drawn from "
            f"six labelled sets, so treat it as orientation rather than a "
            f"threshold."
        )
    else:
        verdict = "uneven"
        detail = (
            f"Above {BENCHMARK_GINI_GOOD}. The four sets that failed in "
            f"Dwivedi-Yu 2023 ran 0.566-0.638, the two that worked 0.533-0.552. "
            f"That cut comes from six labelled sets and does not transfer: "
            f"evenness did NOT separate winners in Clarke 2017, whose pool was "
            f"pre-filtered for even binding."
        )
    out.append(
        {
            "label": "Gap evenness (Gini)",
            "value": f"{gap_gini:.3f}",
            "verdict": verdict,
            "detail": detail,
        }
    )

    return out


def gap_regime_note(gap_gini):
    """One-line guidance on which statistic is likely limiting.

    Included because the composite `normalized_score` does not use `max_gap` at
    all, so a reader relying on the score alone cannot see this distinction.
    """
    if gap_gini > BENCHMARK_GINI_GOOD:
        return (
            "Binding is uneven, so coverage holes are the likely limiting factor - "
            "look at max gap before adding primers to raise average density."
        )
    return (
        "Binding is reasonably even, so density is the likely lever - compare "
        "mean gap against the 2-5 kb range of published successful sets."
    )


def union_coverage(
    positions,
    total_length: int,
    reach: int,
    circular: bool,
    *,
    reverse=(),
    geometry: str = "symmetric",
) -> float:
    """Fraction of a sequence a panel's binding sites reach.

    Module-level and free of instance state because three call sites want it --
    the selection reach, each reporting reach, and the circular-wrap tests that
    duck-type an optimizer with only a `config`. Three implementations of one
    quantity is how this codebase has produced disagreeing coverage numbers
    before; one audit found three different semantics for "coverage" at once.
    That is why the second geometry lives here rather than in a sibling.

    `positions` are the sites the oligo occurs at and `reverse` the sites its
    reverse complement occurs at. Under `symmetric`, the default and the
    convention every recorded figure was produced under, the two are unioned
    and deduplicated and each site is credited `[pos - reach, pos + reach)`;
    a caller that already pooled them passes the pooled list and nothing else,
    and gets the same answer it always got. Under `directional` each site
    reaches one way only, which is what the polymerase does and half the width.

    `docs/validation/2026-09-23-reach-refit-directional.md` refits the reach
    under the second geometry -- 4.4-6.7 kb against 2.9-4.6 -- so the two are
    not interchangeable at one value and neither is chosen here.
    """
    forward = list(positions or ())
    backward = list(reverse or ())
    if not forward and not backward:
        return 0.0
    if total_length == 0:
        return 0.0

    # On a circular target a single site whose span covers the whole sequence
    # covers everything, and the marking loop cannot represent that. The width
    # is geometry-dependent: `2 * reach` symmetric, `reach` directional. Left
    # at the symmetric test this would report 1.0 for a directional model
    # covering half the sequence, and small circular targets -- every plasmid
    # design -- are exactly where it fires.
    width = 2 * reach if geometry == "symmetric" else reach
    if circular and width >= total_length:
        return 1.0

    # No `record_starts` and so no anchor, deliberately and unchanged:
    # `coverage.merged_window_intervals` records that neither this nor
    # `_compute_effective_coverage` confines windows to record boundaries, and
    # making that true here alone would leave two coverage paths disagreeing
    # about a contig edge instead of one.
    covered = _covered_bases(site_spans(forward, backward, reach, geometry), total_length, circular)
    return float(covered) / total_length


def _covered_bases(spans, length: int, circular: bool) -> int:
    """Bases in the union of ``spans``, clipped or wrapped as `mark_span` does.

    Counted from merged intervals rather than by marking a boolean array the
    length of the sequence: against a 144 Mb host that array was a 144 MB
    allocation and a 28 ms sum per call, and a default `optimize` made about
    two hundred (2026-12-23). Each span is cut into the same slices
    `mark_span` assigns, via `slice.indices`, so the count is the bitmap's
    count exactly; `tests/test_union_coverage_is_counted_without_a_bitmap.py`
    checks that against the old implementation.
    """
    lows: list[int] = []
    highs: list[int] = []

    def piece(start: int, stop: int) -> None:
        start, stop, _ = slice(start, stop).indices(length)
        if stop > start:
            lows.append(start)
            highs.append(stop)

    for start, end in spans:
        if circular:
            if start < 0 and end > length:
                return length
            if start < 0:
                piece(0, end)
                piece(length + start, length)
            elif end > length:
                piece(start, length)
                piece(0, end - length)
            else:
                piece(start, end)
        else:
            clipped_start, clipped_end = max(0, start), min(length, end)
            if clipped_end > clipped_start:
                piece(clipped_start, clipped_end)

    if not lows:
        return 0
    lo = np.asarray(lows, dtype=np.int64)
    hi = np.asarray(highs, dtype=np.int64)
    order = np.argsort(lo, kind="stable")
    lo, hi = lo[order], hi[order]
    # With starts sorted, each interval adds what lies beyond the furthest end
    # seen before it.
    reached = np.empty_like(hi)
    reached[0] = lo[0]
    np.maximum.accumulate(hi[:-1], out=reached[1:])
    return int(np.maximum(hi - np.maximum(lo, reached), 0).sum())


def coverage_curve(
    positions,
    total_length: int,
    *,
    selection_reach: int,
    product_reach: int,
    circular: bool,
    geometry: str = "symmetric",
) -> dict[int, float]:
    """Raw coverage at each reporting reach, plus the one used for selection.

    Coverage is meaningless without the reach it was computed at, and the
    published tools do not share a convention: swga 2.0 reports at phi29's
    ~70 kb processivity, NeoSWGA selects at the ~3 kb realistic per-primer
    reach. The same set measures 0.418 at 3 kb and ~1.0 at 70 kb, so a bare
    coverage figure cannot be compared to a published one in either direction.
    Reporting the curve settles that without either convention having to move.

    The selection reach is always included even when it is not one of the
    standard reporting points, so `fg_coverage` can always be located on this
    curve rather than appearing to come from nowhere. The product reach is
    included for the same reason: it is what `headline_coverage` is taken at.

    Moved here from `base_optimizer._compute_coverage_by_reach` on 2026-10-02,
    which was at its size ceiling; that method supplies the two reaches and the
    geometry from its config and is otherwise unchanged.
    """
    if not positions or total_length == 0:
        return {}

    reaches = sorted(set(REPORTING_REACHES) | {int(selection_reach), int(product_reach)})
    return {
        reach: union_coverage(positions, total_length, reach, circular, geometry=geometry)
        for reach in reaches
    }
