"""Background site counts grouped by how well each site matches.

Selectivity counts exact k-mer matches only, so the sites that stringency
actually discriminates against -- those carrying a mismatch or two -- are
invisible to the model. Occupancy then has nothing to weight, and an additive
has nothing to act on.

Counting them is nearly free. The jellyfish ``*_all.txt`` files already hold a
count for every k-mer in the genome, so a primer's 1-mismatch background load
is the sum over its ``3k`` neighbours: 30 lookups for a 10-mer, not a rescan of
the genome.

Two details decide whether the resulting numbers mean anything.

**Canonicalisation.** Jellyfish runs with ``-C``, so a count file holds only the
lexicographically smaller of each k-mer and its reverse complement, never both.
A primer and its reverse complement are the same duplex on double-stranded DNA
and have to count the same. Roughly half of any primer's ``3k`` neighbours are
non-canonical, so looking them up as written would drop half the background
load -- and halving the denominator of a selectivity ratio makes a design look
twice as specific as it is. ``filter._get_rate_for_one_file`` has the same
shape (it tests ``parts[0] in primer_set``) and is latent there only because the
default candidate list is itself read out of these files, and so is already
canonical.

**Double counting.** Sums run over distinct canonical forms, and the classes
are walked nearest first so a site is counted once, in the class of its best
match. Both halves are needed, and canonicalisation is why. Within a class, two
different variants can share a canonical form when a primer is near
palindromic. Across classes, the same stored k-mer can be a 1-mismatch
neighbour read one way and a 2-mismatch neighbour read the other -- a count
file holds only one of each k-mer and its reverse complement -- and until
2026-11-01 that site landed in both classes and was weighted at two different
occupancies by ``occupancy.weighted_site_load``. It fires on 1.4% of random
10-mers, and only above the default ``max_mismatches`` of 1, where class 1 is
the only mismatch class and nothing is above it to collide with.

Memory: ``load_kmer_counts`` holds one dict per (prefix, k), the whole table:
8.3 million entries for a *Drosophila* 12-mer table, of which a design reads
about 0.2%. Since 2026-12-24 a caller that knows its candidate pool calls
``prefetch_pool_counts`` once, which fetches only the forms that pool can need
in one batched ``kmer_tables.counts_for`` per (prefix, k); ``site_counts``
serves those, and loads the whole table only for a form outside them (Known
Issue 3).
"""

import logging
from collections.abc import Iterable
from functools import lru_cache

from neoswga.core.thermodynamics import reverse_complement

logger = logging.getLogger(__name__)

_BASES = ("A", "C", "G", "T")


def canonical_kmer(kmer: str) -> str:
    """The form jellyfish ``-C`` stores: the lexicographic minimum of a k-mer
    and its reverse complement.

    Both describe the same physical duplex, so both must resolve to one count.
    """
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def one_mismatch_variants(seq: str) -> set[str]:
    """Every sequence differing from ``seq`` at exactly one position.

    ``3k`` of them, excluding ``seq`` itself. Shared with
    ``background_filter.BackgroundBloomFilter`` rather than reimplemented, so
    the two cannot disagree about what a mismatch neighbour is.
    """
    variants = set()
    for i, original in enumerate(seq):
        for base in _BASES:
            if base != original:
                variants.add(seq[:i] + base + seq[i + 1 :])
    return variants


def _variants_at_distance(seq: str, n_mismatches: int) -> set[str]:
    """Sequences differing from ``seq`` at exactly ``n_mismatches`` positions.

    Grown one mismatch at a time and filtered by actual Hamming distance,
    because expanding neighbours of neighbours also reaches sequences closer
    than ``n`` (changing a base back, or two edits landing on one position).
    """
    if n_mismatches <= 0:
        return set()

    frontier = {seq}
    for _ in range(n_mismatches):
        grown = set()
        for candidate in frontier:
            grown |= one_mismatch_variants(candidate)
        frontier = grown

    return {v for v in frontier if _hamming(seq, v) == n_mismatches}


def _hamming(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b, strict=True) if x != y)


@lru_cache(maxsize=32)
def load_kmer_counts(prefix: str, k: int) -> dict[str, int]:
    """Canonical k-mer -> count, from a jellyfish ``{prefix}_{k}mer_all.txt``.

    Cached per (prefix, k): mismatch counting makes tens of lookups per primer,
    which is the wrong shape for the line-scan-per-batch the exact path uses.

    Raises rather than returning an empty dict when the file is missing. A zero
    from an absent file is indistinguishable from zero background binding, and
    the second is a strong claim to make from a missing input.
    """
    # Through the table layer, so a KMC database answers as well as a text
    # dump. This still materialises the whole table as a dict, which is its own
    # ceiling on a host genome; asking only for each candidate's neighbours
    # (`kmer_tables.counts_for`) is the change that removes it, and it is a
    # restructuring of the callers rather than of this function.
    from neoswga.core import kmer_tables

    return dict(kmer_tables.iter_table(prefix, k))


# (prefix, k) -> {canonical form: count} for the forms `prefetch_pool_counts`
# asked the table about. Every key is a measurement: `counts_for` answers 0 for
# a form the table does not hold. A form NOT in the dict was never asked about,
# and `_PoolCounts.get` loads the whole table for it rather than answer 0.
_POOL_COUNTS: dict[tuple[str, int], dict[str, int]] = {}


def _forms_needed(primer: str, max_mismatches: int) -> set[str]:
    """The canonical forms `mismatch_class_counts` looks up for ``primer``."""
    forms = {canonical_kmer(primer)}
    for distance in range(1, max(0, int(max_mismatches)) + 1):
        forms |= {canonical_kmer(v) for v in _variants_at_distance(primer, distance)}
    return forms


def prefetch_pool_counts(
    prefixes: Iterable[str], primers: Iterable[str], max_mismatches: int
) -> None:
    """Fetch, in one batch per (prefix, k), every count ``primers`` can need.

    For a caller that knows its candidate pool before it evaluates any panel:
    the optimizer, whose tens of thousands of site-load evaluations all draw on
    that pool. Afterwards ``site_counts`` serves those forms without the whole
    table. Forms already fetched are not asked again, so a second call with an
    overlapping pool costs only its new forms.

    A table that does not exist is skipped, not reported: the lookup that
    needs it raises the same FileNotFoundError it always did, and the callers
    already decide what that means.
    """
    from neoswga.core import kmer_tables

    by_k: dict[int, set[str]] = {}
    for primer in primers:
        by_k.setdefault(len(primer), set()).update(_forms_needed(primer, max_mismatches))
    for k, forms in sorted(by_k.items()):
        for prefix in prefixes:
            known = _POOL_COUNTS.get((prefix, k), {})
            missing = sorted(forms.difference(known))
            if not missing:
                continue
            try:
                fetched = kmer_tables.counts_for(prefix, k, missing)
            except (FileNotFoundError, OSError):
                continue
            _POOL_COUNTS.setdefault((prefix, k), known).update(fetched)


def forget_pool_counts() -> None:
    """Drop every fetched count, e.g. before a table is rewritten in-process."""
    _POOL_COUNTS.clear()


def pool_counts_held() -> int:
    """How many fetched counts are held, over every (prefix, k)."""
    return sum(len(counts) for counts in _POOL_COUNTS.values())


class _PoolCounts:
    """The fetched counts of one (prefix, k), behind the ``.get`` of a dict.

    A form outside them loads the whole table, once, and is answered from it,
    so a lookup the fetch did not anticipate is slower, never zero.
    """

    def __init__(self, prefix: str, k: int, counts: dict[str, int]):
        self._prefix, self._k, self._counts = prefix, k, counts
        self._whole: dict[str, int] | None = None

    def get(self, form: str, default: int = 0) -> int:
        count = self._counts.get(form)
        if count is not None:
            return count
        if self._whole is None:
            logger.debug(
                "%s is outside the counts fetched for %s at k=%d; loading the whole table",
                form,
                self._prefix,
                self._k,
            )
            self._whole = load_kmer_counts(self._prefix, self._k)
        return self._whole.get(form, default)


def site_counts(prefix: str, k: int):
    """Counts for the occupancy path: the fetched pool's, else the whole table.

    Returns an object with a dict's ``.get``. Both answers are exact for every
    form; the first holds only what ``prefetch_pool_counts`` fetched.
    """
    counts = _POOL_COUNTS.get((prefix, k))
    if counts is None:
        return load_kmer_counts(prefix, k)
    return _PoolCounts(prefix, k, counts)


def _count_of(
    kmers: Iterable[str],
    tables: list,
    claimed: set[str] | None = None,
) -> int:
    """Total count over distinct canonical forms, across all genomes.

    ``claimed`` carries the canonical forms already counted in a NEARER
    mismatch class. A form in it is skipped, and every form counted here is
    added to it, so a site enters exactly one class -- the class of its best
    match. Passing ``None`` counts every form and keeps no record, which is the
    right behaviour for a caller asking about one class in isolation.

    The totals do not depend on iteration order: within one call each distinct
    canonical form is visited once either way, and the ordering that decides
    which class claims a shared form is the caller's loop over distances.
    """
    total = 0
    for canonical in {canonical_kmer(kmer) for kmer in kmers}:
        if claimed is not None:
            if canonical in claimed:
                continue
            claimed.add(canonical)
        for table in tables:
            total += table.get(canonical, 0)
    return total


def mismatch_class_counts(
    primer: str, prefixes: list[str], max_mismatches: int = 1
) -> dict[int, int]:
    """Binding-site counts for ``primer``, grouped by mismatch count.

    Args:
        primer: Primer sequence.
        prefixes: K-mer file prefixes to sum over. Multiple background genomes
            contribute additively -- a primer binding two hosts carries both
            loads.
        max_mismatches: Highest class to report. 0 reproduces exact-match
            counting, which is the reduction the occupancy model is checked
            against.

    Returns:
        ``{mismatch_count: sites}`` for 0..max_mismatches. Classes are
        disjoint, and a site falls in the class of its BEST match.
    """
    k = len(primer)
    tables = [site_counts(prefix, k) for prefix in prefixes]

    # Walked nearest class first, carrying the canonical forms already counted.
    #
    # A site is one physical duplex and must be weighted at one occupancy, so
    # it belongs to the class of its best match. Canonicalisation is what makes
    # that non-obvious: the same stored k-mer can be a 1-mismatch neighbour of
    # the primer read one way and a 2-mismatch neighbour read the other, since
    # a count file holds only one of each k-mer and its reverse complement. Two
    # classes then counted one site and `weighted_site_load` weighted it twice,
    # at two different occupancies. Measured on random 10-mers, 1.4% have a
    # canonical form shared between the distance-1 and distance-2 classes.
    #
    # This subsumes the explicit "drop variants canonicalising onto the primer"
    # filter that used to sit in the loop: class 0 claims the primer's own form
    # first, so a near-palindrome's 1-mismatch neighbour that reads as the
    # primer on the other strand is skipped exactly as before. At the default
    # `max_mismatches=1` the result is unchanged, bit for bit -- only classes 0
    # and 1 exist, and that pair was already disjoint.
    claimed: set[str] = set()
    counts = {0: _count_of([primer], tables, claimed)}
    for distance in range(1, max_mismatches + 1):
        counts[distance] = _count_of(_variants_at_distance(primer, distance), tables, claimed)

    return counts
