from dataclasses import replace
from neoswga.core.base_optimizer import OptimizationResult, OptimizationStatus, PrimerSetMetrics
from neoswga.core.ensemble_comparison import _select_ensemble_winner
from neoswga.core.pool_objective import PoolObjective, PoolConstraints
# method a: more coverage, poor selectivity; method b: less coverage, high selectivity
M = {("A",): dict(fg_coverage=0.60, effective_fg_coverage=0.60, selectivity_ratio=2.0, total_bg_sites=900,
                  dimer_risk_score=0.0, gap_gini=0.3, tm_range=(30, 32)),
     ("B",): dict(fg_coverage=0.55, effective_fg_coverage=0.55, selectivity_ratio=90.0, total_bg_sites=10,
                  dimer_risk_score=0.0, gap_gini=0.3, tm_range=(30, 32))}
def metrics(panel): return replace(PrimerSetMetrics.empty(), **M[tuple(panel)])
res = {m: OptimizationResult((p,), 1, OptimizationStatus.SUCCESS, metrics([p]), 1, m) for m, p in (("a","A"),("b","B"))}
obj = PoolObjective(metrics, PoolConstraints(coverage_metric="effective"))
for app in ("clinical", "metagenomics"):
    ns = {m: round(r.metrics.normalized_score(application=app), 3) for m, r in res.items()}
    print(app, "normalized:", ns, "| winner without objective:", _select_ensemble_winner(res, app),
          "| winner with objective (CLI path):", _select_ensemble_winner(res, app, obj))
