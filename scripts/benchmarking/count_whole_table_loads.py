"""Run one neoswga command in-process and report every whole-table k-mer load.

Usage:
    python scripts/benchmarking/count_whole_table_loads.py <neoswga arguments...>

For example:
    python scripts/benchmarking/count_whole_table_loads.py evaluate-set \\
        -j params.json --primers ACGT... -o out

Wraps ``mismatch_counts.load_kmer_counts`` (keeping its cache), runs the
command through ``cli_unified.main``, and prints one ``RESULT`` line with the
exit code, wall time, peak resident memory of this process, the number of
whole tables loaded and the seconds spent loading them, and how many counts
``prefetch_pool_counts`` holds; then one ``RESULT`` line per table loaded.
Known Issue 3; ``docs/validation/2026-12-28-an-evaluated-set-fetches-only-its-counts.md``.

To compare two checkouts, set PYTHONPATH to the checkout and run without
``python -I``, which ignores PYTHONPATH.
"""

from __future__ import annotations

import functools
import resource
import sys
import time

from neoswga.core import mismatch_counts as mc

_inner = mc.load_kmer_counts.__wrapped__
_loads: list[tuple[str, int, int, float]] = []


@functools.lru_cache(maxsize=32)
def _timed_load(prefix: str, k: int) -> dict[str, int]:
    started = time.perf_counter()
    table = _inner(prefix, k)
    _loads.append((prefix.rsplit("/", 1)[-1], k, len(table), time.perf_counter() - started))
    return table


def main() -> None:
    mc.load_kmer_counts = _timed_load
    from neoswga import cli_unified

    sys.argv = ["neoswga", *sys.argv[1:]]
    started = time.perf_counter()
    code = 0
    try:
        cli_unified.main()
    except SystemExit as exc:
        code = exc.code
    wall = time.perf_counter() - started
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # ru_maxrss is bytes on macOS and kilobytes on Linux.
    peak_gb = peak / 1e9 if sys.platform == "darwin" else peak / 1e6
    print(
        f"RESULT exit={code} wall={wall:.2f}s peak_rss={peak_gb:.2f}GB "
        f"whole_loads={len(_loads)} load_seconds={sum(s for *_, s in _loads):.2f} "
        f"pool_held={mc.pool_counts_held()}"
    )
    for name, k, entries, seconds in _loads:
        print(f"RESULT   load {name} k={k}: {entries:,} entries, {seconds:.2f} s")


if __name__ == "__main__":
    main()
