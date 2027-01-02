"""Tabulate the delivered panels of the main and fix arms."""

import json
import os

B1 = os.environ["B1_WORK"]
rc = str.maketrans("ACGT", "TGCA")
canon = lambda p: min(p, p.translate(rc)[::-1])
cols = ["fg_coverage", "total_background_sites", "selectivity_ratio", "max_gap_bp", "gap_gini"]
print("n arm  " + " ".join(cols) + " host_sites_per_mb  rc_primers  stage_stops  wall_s")
for n in (6, 12, 24):
    sets = {}
    for arm in ("main", "fix"):
        e = json.load(open(f"{B1}/eval_{arm}_n{n}/evaluation.json"))
        m = e.get("metrics", e)
        r = [json.loads(l) for l in open(f"{B1}/{arm}_n{n}.jsonl")][-1]
        panel = r["set0"]
        sets[arm] = {canon(p) for p in panel}
        flipped = sum(p != canon(p) for p in panel)
        stops = ",".join(
            f"{s['stage']}:{s.get('evaluations')}:{s.get('stop_reason')}"
            for s in r["stages"]
            if s.get("evaluations")
        )
        vals = [m.get(c) for c in cols]
        hs = m.get("total_background_sites") / 143.726002
        print(
            n,
            arm,
            " ".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in vals),
            f"{hs:.3f}",
            f"{flipped}/{len(panel)}",
            stops,
            r["wall_seconds"],
        )
    a, b = sets["main"], sets["fix"]
    print(f"  Jaccard (binding-site sets) {len(a & b) / len(a | b):.2f}")
