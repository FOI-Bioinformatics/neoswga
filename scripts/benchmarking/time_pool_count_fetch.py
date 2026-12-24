"""Time one batched pool fetch against loading a whole k-mer table.

Usage:
    python scripts/benchmarking/time_pool_count_fetch.py <prefix> <k> [n_primers] [max_mismatches]

Draws ``n_primers`` random k-mers (seed 0), asks the table for every canonical
form they need (``mismatch_counts._forms_needed``, the set
``prefetch_pool_counts`` fetches) in one ``kmer_tables.counts_for`` call, then
loads the whole table as ``load_kmer_counts`` does, and checks the two agree on
every requested form. Prints one line. A KMC database is answered by
intersection and a jellyfish text table by one streaming scan, so the result
depends on which the prefix holds; run it against both where both exist.
"""

from __future__ import annotations

import random
import sys
import time

from neoswga.core import kmer_tables
from neoswga.core import mismatch_counts as mc


def main() -> None:
    prefix, k = sys.argv[1], int(sys.argv[2])
    n_primers = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    max_mismatches = int(sys.argv[4]) if len(sys.argv) > 4 else 1

    rng = random.Random(0)
    pool = ["".join(rng.choice("ACGT") for _ in range(k)) for _ in range(n_primers)]
    forms = sorted(set().union(*(mc._forms_needed(p, max_mismatches) for p in pool)))

    started = time.perf_counter()
    fetched = kmer_tables.counts_for(prefix, k, forms)
    fetch_seconds = time.perf_counter() - started

    started = time.perf_counter()
    whole = mc.load_kmer_counts(prefix, k)
    load_seconds = time.perf_counter() - started

    disagree = sum(1 for form in forms if fetched[form] != whole.get(form, 0))
    print(
        f"{prefix} k={k}: {len(forms):,} forms for {n_primers} primers; "
        f"batched fetch {fetch_seconds:.2f} s, whole load {load_seconds:.2f} s "
        f"({len(whole):,} entries); disagreeing forms {disagree}"
    )


if __name__ == "__main__":
    main()
