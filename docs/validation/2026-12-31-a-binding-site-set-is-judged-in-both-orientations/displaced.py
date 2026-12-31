"""Which candidates entered and left the 2,000 shortlist under B1, and their figures."""

import os

import pandas as pd

B1 = os.environ["B1_WORK"]
rc = str.maketrans("ACGT", "TGCA")
canon = lambda p: min(p, p.translate(rc)[::-1])
m = pd.read_csv(f"{B1}/main/step2_df.csv")
f = pd.read_csv(f"{B1}/fix/step2_df.csv")
m["set"] = m["primer"].map(canon)
f["set"] = f["primer"].map(canon)
left = m[~m["set"].isin(f["set"])]
entered = f[~f["set"].isin(m["set"])]
entered_rc = entered[entered["primer"] != entered["set"]]
print("columns", list(m.columns))
for name, d in (
    ("left", left),
    ("entered", entered),
    ("entered, reverse complement", entered_rc),
    ("main all", m),
    ("fix all", f),
):
    print(
        f"{name:28s} n={len(d):4d} fg_count median {d['fg_count'].median():6.1f}  bg_count median {d['bg_count'].median():6.1f}  bg_count mean {d['bg_count'].mean():6.1f}"
    )
