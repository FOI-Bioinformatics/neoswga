"""Does run_panel_search (the path `optimize` takes) advance an inventory frontier on a short panel?"""
from dataclasses import replace
from neoswga.core.base_optimizer import OptimizationResult, OptimizationStatus, OptimizerConfig, PrimerSetMetrics
from neoswga.core.optimization_service import OptimizationRequest, run_panel_search
from neoswga.core.candidate_source import INVENTORY_EXHAUSTED, FRONTIER_EXHAUSTED

POOL = ["AAAAAAAAAAAA","CCCCCCCCCCCC","ACACACACACAC","AGAGAGAGAGAG","ATATATATATAT","CACACACACACA","GAGAGAGAGAGA","TATATATATATA"]

class Source:
    kind = "inventory"
    def __init__(s): s.f, s.advances = 2, 0
    def initial(s, limit=None): return POOL[:s.f]
    def frontier(s): return POOL[:s.f]
    def advance(s, keep=()):
        if s.f >= len(POOL): return False
        s.advances += 1; s.f = min(len(POOL), s.f * 2); return True
    def universe_size(s): return len(POOL)
    def examined(s): return s.f
    def exhausted(s): return s.f >= len(POOL)
    def exhaustion(s): return INVENTORY_EXHAUSTED if s.exhausted() else FRONTIER_EXHAUSTED
    def attach_positions(s, c): pass
    def ensure_positions(s, seq): pass
    def describe(s): return {"frontier": s.f}

class Opt:
    """Returns one primer whatever it is asked for: a short panel, no limits configured."""
    conditions = None; bg_prefixes = []; bg_seq_lengths = []; fg_prefixes = ["fg"]
    config = OptimizerConfig(swap_max_evaluations=10, swap_max_seconds=1, verbose=False)
    name = "stub"
    def __init__(s): s.calls = []
    def compute_metrics(s, panel):
        return replace(PrimerSetMetrics.empty(), fg_coverage=0.1 * len(set(panel)), total_bg_sites=0)
    def optimize(s, candidates, target_size, **kw):
        s.calls.append(len(candidates))
        p = (candidates[-1],)
        return OptimizationResult(p, 1, OptimizationStatus.PARTIAL, s.compute_metrics(p), 1, "stub")

src, opt = Source(), Opt()
r = run_panel_search(OptimizationRequest(opt, tuple(src.initial()), 4, candidate_source=src))
print("pool sizes the optimizer was run on:", opt.calls, "advances:", src.advances)
print("frontier stage:", [s for s in r.stage_history if s.get("stage") == "frontier_search"][0]["stop_reason"])
