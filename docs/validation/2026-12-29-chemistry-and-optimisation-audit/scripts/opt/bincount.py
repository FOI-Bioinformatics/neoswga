from collections import Counter
from neoswga.core.dominating_set_optimizer import CoverageRegion
from neoswga.core.hybrid_optimizer import HybridOptimizer
r = CoverageRegion("g", 0, 100, {"A", "B"})
bins_by_primer = {"A": {r}, "B": {r}}
counts = HybridOptimizer._bin_occupancy(bins_by_primer)
print("before", dict(counts))
# exactly the decrement in HybridOptimizer._network_refine after removing A
for b in bins_by_primer["A"]:
    counts[b] -= 1
    if counts[b] <= 0:
        del counts[b]
print("after removing A", dict(counts))
print("unique_bins(B) as the loop computes it:",
      sum(1 for b in bins_by_primer["B"] if counts[HybridOptimizer._bin_key(b)] == 1))
