"""Show that Stage-2 `_network_refine` prices coverage on stale bin counts."""
import tempfile, numpy as np, h5py
from unittest import mock
from neoswga.core.position_cache import PositionCache
from neoswga.core.hybrid_optimizer import HybridOptimizer
from neoswga.core import stage2_connectivity

L = 200_000
# A and B share region X; C and D share region Y. Primers are 10-mers.
P = {"AAAACCCCGG": [10_000, 14_000], "AAAAGGGGCC": [10_000, 14_000],
     "ACACACGTGT": [150_000, 154_000], "AGAGAGTCTC": [150_000, 154_000]}
d = tempfile.mkdtemp(dir=".")
prefix = f"{d}/t"
with h5py.File(f"{prefix}_10mer_positions.h5", "w") as h:
    for p, s in P.items():
        h.create_dataset(p, data=np.array(s, dtype=np.int64))
cache = PositionCache([prefix], list(P))
opt = HybridOptimizer(position_cache=cache, fg_prefixes=[prefix], fg_seq_lengths=[L],
                      bin_size=1_000, coverage_reach=3_000)
# Neutralise the network axis so the coverage-cost axis alone decides.
with mock.patch.object(stage2_connectivity.InducedSubgraphSpectra, "measure",
                       lambda self, nodes: (0.0, 0)):
    out = opt._network_refine(list(P), target_count=2, verbose=False, coverage_floor_set=None)
print("delivered by the refinement:", out)
print("binned coverage of refinement:", round(opt._calculate_coverage(out), 4))
best = ["AAAACCCCGG", "ACACACGTGT"]
print("binned coverage of one-per-region:", round(opt._calculate_coverage(best), 4))

# Counterfactual: the same loop with the decrement keyed the way the count is.
from collections import Counter
from neoswga.core.dominating_set_optimizer import CoverageRegion
class Keyed(Counter):
    def _k(self, k): return HybridOptimizer._bin_key(k) if isinstance(k, CoverageRegion) else k
    def __getitem__(self, k): return super().__getitem__(self._k(k))
    def __setitem__(self, k, v): super().__setitem__(self._k(k), v)
    def __delitem__(self, k): super().__delitem__(self._k(k))
orig = HybridOptimizer._bin_occupancy
with mock.patch.object(HybridOptimizer, "_bin_occupancy", staticmethod(lambda b: Keyed(orig(b)))), \
     mock.patch.object(stage2_connectivity.InducedSubgraphSpectra, "measure", lambda self, nodes: (0.0, 0)):
    out2 = opt._network_refine(list(P), target_count=2, verbose=False, coverage_floor_set=None)
print("with the decrement keyed correctly:", out2, round(opt._calculate_coverage(out2), 4))
