from dataclasses import replace
from neoswga.core.base_optimizer import PrimerSetMetrics
from neoswga.core.selectivity import selectivity_from_loads
E = PrimerSetMetrics.empty()
print("empty metrics:", round(E.normalized_score(), 4))
hostfree = replace(E, fg_coverage=0.5, selectivity_ratio=selectivity_from_loads(120.0, 0.0), dimer_risk_score=0.0, gap_gini=0.4, tm_range=(30.0, 34.0))
withhost = replace(hostfree, selectivity_ratio=selectivity_from_loads(120.0, 12.0))
print("host-free (no background genome):", round(hostfree.normalized_score(), 4), "selectivity_ratio", hostfree.selectivity_ratio)
print("same panel, ratio 10 against a host:", round(withhost.normalized_score(), 4))
print("custom weights summing to 2:", round(replace(hostfree).normalized_score(coverage_w=1.0, selectivity_w=1.0), 4))
