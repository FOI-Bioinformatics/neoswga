"""refine_by_swaps' unbounded scan spends max_evaluations across rounds, pair by pair in pool order."""
from neoswga.core.swap_refinement import refine_by_swaps
class NoDimers:
    def dimerises(self, c, s): return False
class Obj:
    # coverage = sum of per-primer values; the best candidate sits at the END of the pool
    def __init__(self, v): self.v = v
    def shortfall(self, p): return 0.0
    def coverage(self, p): return sum(self.v[x] for x in p)
    def metrics(self, p):
        class M: total_bg_sites = 0
        return M()
panel = [f"P{i}" for i in range(12)]
pool = [f"C{i}" for i in range(2000)]
v = {p: 1.0 for p in panel}; v.update({c: 1.01 for c in pool}); v["C1999"] = 50.0
for budget in (10_000, 30_000):
    r = refine_by_swaps(panel, pool, None, None, NoDimers(), objective=Obj(v), max_evaluations=budget, max_seconds=60)
    print(budget, "swaps", r.swaps, "evals", r.evaluations, r.stop_reason, "found C1999:", "C1999" in r.primers)
