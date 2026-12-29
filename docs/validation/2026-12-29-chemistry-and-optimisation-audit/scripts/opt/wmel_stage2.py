"""Stage-2 network refinement on the prepared wMel shortlist (target only, no host),
with the shipped bin counter and with the decrement keyed as the count is."""
import sys, logging, numpy as np, pandas as pd
from pathlib import Path
from collections import Counter
from unittest import mock
logging.disable(logging.WARNING)
from neoswga.core.position_cache import PositionCache
from neoswga.core.hybrid_optimizer import HybridOptimizer
from neoswga.core.dominating_set_optimizer import CoverageRegion
from neoswga.core.coverage import union_coverage
# Repository root is five levels up from this file.
W = str(Path(__file__).resolve().parents[5] / "examples/wolbachia_pool_design/work")
prefix, L = f"{W}/wmel", 1267782
pool = pd.read_csv(f"{W}/step3_df.csv")["primer"].astype(str).tolist()[: int(sys.argv[1])]
cache = PositionCache([prefix], pool)
def cov(p):
    pos = np.unique(np.concatenate([cache.get_positions(prefix, x, "both") for x in p]))
    return round(union_coverage(pos.tolist(), L, 3000, False), 4)
class Keyed(Counter):
    def _k(self, k): return HybridOptimizer._bin_key(k) if isinstance(k, CoverageRegion) else k
    def __getitem__(self, k): return super().__getitem__(self._k(k))
    def __setitem__(self, k, v): super().__setitem__(self._k(k), v)
    def __delitem__(self, k): super().__delitem__(self._k(k))
orig = HybridOptimizer._bin_occupancy
for n in (6, 12, 24):
    rows = {}
    for label, patch in (("shipped", None), ("keyed", staticmethod(lambda b: Keyed(orig(b))))):
        opt = HybridOptimizer(position_cache=cache, fg_prefixes=[prefix], fg_seq_lengths=[L],
                              coverage_reach=3000, max_dimer_bp=3, polymerase="phi29")
        ctx = mock.patch.object(HybridOptimizer, "_bin_occupancy", patch) if patch else mock.MagicMock()
        with ctx:
            r = opt.optimize(pool, final_count=n, verbose=False)
            s1 = r.stage1_ordered_primers
            raw = opt._network_refine(list(r.stage1_primers), n, verbose=False, coverage_floor_set=None)
        rows[label] = (raw, r.primers)
        print(n, label, "stage1", len(r.stage1_primers), "| refinement cov", cov(raw),
              "| delivered cov", cov(r.primers), "| prefix cov", cov(s1[:n]),
              "| delivered==prefix", list(r.primers) == list(s1[:n]))
    a, b = rows["shipped"][1], rows["keyed"][1]
    print(n, "delivered Jaccard shipped vs keyed:", round(len(set(a) & set(b)) / len(set(a) | set(b)), 3))
