"""Step 2 on the background-aggregate test world, with and without the B1 rescue.

With the rescue switched off (stored spelling only, as before B1), the table
should reproduce the hash recorded on 8e0ff18. With it on, the figures below
are the new baseline.
"""

import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3]))
import tests.test_the_background_gate_reads_the_aggregate as T
from neoswga.core import filter as F


def run(stored_only):
    real = F.deliverable_orientation
    if stored_only:
        F.deliverable_orientation = lambda p: p if F.filter_extra(p) else None
    try:
        root = pathlib.Path(tempfile.mkdtemp())
        paths, _ = T._build_world(root)
        table, stats = T._read_outputs(T._run_filter(root, T._params(root, paths)))
    finally:
        F.deliverable_orientation = real
    return table, stats


rc = str.maketrans("ACGT", "TGCA")
for stored_only in (True, False):
    table, stats = run(stored_only)
    flipped = int(
        (table["primer"] != table["primer"].map(lambda p: min(p, p.translate(rc)[::-1]))).sum()
    )
    print(
        "stored_only" if stored_only else "both_orientations",
        "rows",
        len(table),
        "reverse-complement rows",
        flipped,
    )
    print("  funnel", {k: stats[k] for k in T.BASELINE_FUNNEL})
    print(
        "  digest",
        T._baseline_digest(table),
        "matches 8e0ff18:",
        T._baseline_digest(table) == T.BASELINE_TABLE_SHA,
    )
