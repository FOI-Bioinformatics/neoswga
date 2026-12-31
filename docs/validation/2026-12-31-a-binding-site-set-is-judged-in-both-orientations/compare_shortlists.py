"""Compare the step-2 funnel and shortlists of the main and fix preparations."""

import collections
import json
import os
import sys

import pandas as pd

B1 = os.environ["B1_WORK"]
rc = str.maketrans("ACGT", "TGCA")
canon = lambda p: min(p, p.translate(rc)[::-1])
out = {}
for label in ("main", "fix"):
    stats = json.load(open(f"{B1}/{label}/filter_stats.json"))
    s2 = pd.read_csv(f"{B1}/{label}/step2_df.csv")
    s3 = pd.read_csv(f"{B1}/{label}/step3_df.csv")
    keys = [k for k in stats if k.startswith("after_") or k in ("total_kmers", "final_candidates")]
    print(label, {k: stats[k] for k in keys})
    flipped = (s2["primer"] != s2["primer"].map(canon)).sum()
    ends = collections.Counter(p[-1] for p in s2["primer"])
    print(f"  step2 rows {len(s2)}, reverse-complement spellings {flipped}, step3 rows {len(s3)}")
    print("  3' base", {b: round(ends[b] / len(s2), 3) for b in "ACGT"})
    out[label] = s2
m = set(out["main"]["primer"].map(canon))
f = set(out["fix"]["primer"].map(canon))
print(
    f"binding-site sets: main {len(m)}, fix {len(f)}, shared {len(m & f)}, Jaccard {len(m & f) / len(m | f):.3f}"
)
