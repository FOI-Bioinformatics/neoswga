# D. Optimisation audit (primer-set optimisers and performance optimisations)

Auditor area: OPTIMISATIONS. Finding prefix "O". Repository at main 14fb415, read-only.
All scripts referred to below are in
`opt/` and were run with
`~/miniforge3/envs/neoswga313/bin/python`. The only run on real sequence was a Stage-1/Stage-2
call on the prepared wMel 12-mer shortlist (target only, no host; peak RSS 399 MB, 32 s).

## 1. Scope: files read

Read in full or in the relevant parts: `unified_optimizer.py` (run_optimization, _run_ensemble,
_dispatch_optimizer, _build_optimizer_config, selection-weight notes), `optimization_service.py`
(all), `panel_refinement.py` (all), `swap_refinement.py` (all), `hybrid_optimizer.py`
(optimize, _network_refine, Stage-1 floor, bin helpers, _calculate_coverage, _prune_background,
wrapper), `stage2_ranking.py` (all), `stage2_connectivity.py` (seeding), `dominating_set_optimizer.py`
(BipartiteGraph, greedy, stop rules, ILP), `dominating_set_adapter.py` (all),
`background_aware_optimizer.py` (header, wrapper), `network_optimizer.py` (greedy, scoring,
connectivity), `clique_optimizer.py` (graph, enumeration, optimize), `ilp_solver.py` (all),
`ensemble_comparison.py` (all), `panel_score.py` (all), `base_optimizer.py` (metrics dataclass,
compute_metrics, coverage helpers, Gini, dimer risk, site loads), `pool_metrics.py`
(compute_pool_metrics), `pool_objective.py` (cache, limits), `panel_acceptance.py`
(constraints, enforce/apply), `pool_planner.py` (repair_panel, _assess), `search_control.py`
(defaults, search_frontiers), `candidate_source.py` (frontier classes, open_design_source),
`lazy_dimer.py` (all), `dimer_matrix.py` (build), `dimer.py` (is_dimer_fast,
heterodimer_matrix_fast, dimer_validation_issue), `position_cache.py` (load/release/get_positions/
_load_all_positions), `mismatch_counts.py` (all), `occupancy_coverage.py` (all), `coverage.py`
(union_coverage, _covered_bases, site_spans), `selectivity.py`, `selection_weights.py`
(build_unread_network_optimizer, warning), `panel_evaluation.py` (dimer rule),
`validation_record.py` (limit_violation_issue), `design_result.py` (blocking codes).
Skimmed only: `set_size_optimizer.py`, `pareto_frontier.py`, `deficit_objective.py`,
`panel_beam.py`, `panel_contraction.py`, `amplicon_network.py` (no default-path caller found for
the last).

Records checked before reporting: CLAUDE.md, `docs/development/implementation-notes.md`,
`design-contracts.md`, `KNOWN_ISSUES.md`, `docs/validation/optimization_audit_2026-09-19.md`,
`2026-12-16-functionality-and-performance-audit.md`, `2026-09-23-stage-one-alignment.md`,
`frontier_refill_on_optimize_2026-09-19.md`, `2026-10-26-stage2-determinism.md`,
`selection_weights_are_inert_2026-09-21.md`, `2026-12-23-stage2-and-coverage-without-copies.md`,
`2026-11-24-tier2-bug-sweep.md`, the swga-chemistry skill's known-issues list, items 14-15, and the
user's memory note on the swap clock.

## 2. Findings

| ID | Sev | Title | Location | Default path? |
|---|---|---|---|---|
| O1 | P1 | Stage-2 network refinement never decrements its coverage counter, so the coverage-cost axis is stale after the first removal | `hybrid_optimizer.py:945-948` | yes |
| O2 | P2 | `optimize` widens the inventory frontier (up to 4 doublings) whenever a panel is short, contrary to the recorded 2026-09-19 decision | `optimization_service.py:553-582`, `search_control.py:163-238`, `unified_optimizer.py:821-830` | yes, conditional |
| O3 | P2 | The default post-selection swap refinement spends its 10,000-evaluation budget across rounds pair by pair, so on a realistic pool it sees only a pool prefix and makes at most one or two swaps | `swap_refinement.py:513-560`, `panel_refinement.py:82-92` | yes |
| O4 | P2 | Ensemble winner is chosen by `panel_rank` (shortfall, effective coverage, host sites), not by `normalized_score`; `--application` does not change the winner | `unified_optimizer.py:220-224,283`, `ensemble_comparison.py:28-40` | no (ensemble) |
| O5 | P2 | `clique` enumeration is not reproducible across processes once `max_cliques` binds (string-hash order) | `clique_optimizer.py:175-243` | no (clique) |
| O6 | P3 | Item 14 re-verified: four coverage thresholds remain, on three different quantities; background-aware header still advertises a 0.95 floor and a 10-20x reduction | `dominating_set_adapter.py:191-193`, `clique_optimizer.py:564-566`, `hybrid_optimizer.py:1278-1282`, `background_aware_optimizer.py:15-18` | labels only |
| O7 | P3 | `dimer_penalty` is inert on `hybrid`/`background-aware`, but the log and docstring say it is applied | `unified_optimizer.py:542-547`, `hybrid_optimizer.py:240-242,335-347` | message only |
| O8 | P3 | CLI path always attaches a pool objective before `hybrid` runs, so the Stage-1 floor compares effective coverage, not the raw binned coverage the docstring and CLAUDE.md describe | `unified_optimizer.py:769`, `optimization_service.py:325`, `hybrid_optimizer.py:1003-1015` | yes (documentation) |
| O9 | P3 | `normalized_score` credits full selectivity (0.30) when there is no background; custom weights are not normalised | `panel_score.py:150-153`, `selectivity.py:42-43` | reporting |
| O10 | P3 | Smaller unknown-is-not-zero and documentation items (bg_coverage 0.0 vs None, dimer-risk 0.1 fallback, "Stage 1 stops at the coverage target", ILP budget semantics, score field semantics, dense-matrix blind spot for a self-dimering fixed primer) | various | mostly no |

---

### O1 (P1) Stage-2 network refinement prices coverage on stale bin counts

- **File:line**: `neoswga/core/hybrid_optimizer.py:945-948` (inside `_network_refine`).
- **What the code assumes**: `bin_counts` is a `Counter` keyed by `_bin_key(region)` =
  `(chromosome, start, end)` (built by `_bin_occupancy`, line 1105-1116). The removal loop reads it
  with the same key (`bin_counts[self._bin_key(b)] == 1`, line 921) but decrements it with the
  region OBJECT:
  ```python
  for b in bins_by_primer.get(best_to_remove, ()):
      bin_counts[b] -= 1
      if bin_counts[b] <= 0:
          del bin_counts[b]
  ```
  `CoverageRegion.__hash__` equals the tuple's hash but its dataclass `__eq__` never equals a tuple,
  so `bin_counts[b]` is a new key: the Counter creates it at -1 and the `<= 0` branch deletes it.
  The tuple-keyed count is never changed. After the first removal every primer's "unique bins"
  is computed as if all Stage-1 primers were still present, so a bin whose other coverer was just
  removed still reads as shared and its last coverer is priced as free to remove. This is the
  failure the axis was added to prevent (the 94.0 -> 64.9% regression recorded in the comment at
  line 875-886), reintroduced from step 2 onward.
- **Reference**: internal consistency (the module's own `_bin_key` docstring and
  `tests/test_stage2_keeps_the_sole_coverer.py`, which tests the initial count only).
- **Evidence**:
  - `bincount.py` (the exact decrement on a two-primer bin):
    `before {('g', 0, 100): 2}` / `after removing A {('g', 0, 100): 2}` / `unique_bins(B) ... 0`.
  - `stale_refine.py` (4 primers; A,B share region X, C,D share region Y; target 2; network axis
    neutralised so the coverage axis decides): shipped code delivers `['ACACACGTGT','AGAGAGTCTC']`
    (both from Y, binned coverage 0.0524); with the decrement keyed like the count it delivers one
    per region, coverage 0.1049.
  - `wmel_stage2.py 2000` on the prepared wMel shortlist (target only, no host, no reaction
    conditions, reach 3 kb, symmetric union coverage at 3 kb):

    | n | Stage 1 | refinement cov shipped | keyed | delivered shipped | keyed | Jaccard |
    |---|---|---|---|---|---|---|
    | 6 | 14 | 0.6503 | 0.6461 | 0.6503 | 0.6461 | 0.714 |
    | 12 | 20 | 0.7334 | 0.7310 | 0.7334 | 0.7310 | 0.714 |
    | 24 | 40 | 0.7718 | 0.7935 | 0.7772 (prefix fallback) | 0.7935 | 0.655 |

    The shipped n=12 figure 0.7334 matches the recorded wMel/Drosophila n=12 figure before the
    post-hybrid swap, which is a check that this harness reproduces the recorded stage.
- **Reaches default path?** Yes. `optimize` -> `hybrid` -> `HybridOptimizer.optimize` ->
  `_network_refine` whenever Stage 1 returns more than `num_primers`
  (`stage1_count = max(n+8, 1.67n)`, so on every run that Stage 1 does not stop early). Also
  `background-aware` (same class). Its output is then the starting point of the shared swap
  refinement (O3) and is subject to the Stage-1 floor.
- **Remedy**: decrement `bin_counts[self._bin_key(b)]`; add a test that removes two primers in
  sequence and checks the second removal sees the updated count.
- **Changes delivered panels if fixed?** Yes, at all three sizes measured (Jaccard 0.66-0.71).
  The coverage effect was mixed on this one pair without a host: -0.004, -0.002, +0.016. Because
  the axis is ranked against the network score, a correct count does not guarantee more coverage.
  One pair, no host, no post-swap: "no benefit or harm demonstrated in general".

### O2 (P2) `optimize` advances the inventory frontier on a short panel

- **File:line**: `unified_optimizer.py:821-830` returns `CandidateFrontier(source)` whose `.source`
  is an `InventoryCandidateSource` whenever `filter` wrote a stage-2 inventory;
  `unified_optimizer.py:1098` forwards it; `_dispatch_optimizer` passes it to `run_panel_search`
  (`unified_optimizer.py:771-779`); `optimization_service.py:553-582` calls `search_frontiers` with
  `optimizer.config.max_frontier_refills` (default 4, `search_control.py:16`), and `assess`
  marks a panel unqualified when `len(panel) < target_size` (line 560). `InventoryCandidateSource.
  advance` (candidate_source.py:209-241) doubles the frontier.
- **What the code assumes**: a short panel is a failed attempt worth re-running on a wider pool.
- **Reference**: the project's own decision, `docs/development/implementation-notes.md:130-139`
  and `docs/validation/frontier_refill_on_optimize_2026-09-19.md`: widening `optimize`'s pool on
  Wolbachia moved the panel (Jaccard 0.50/0.26/0.17) and cut density 12-42%; "Do not give
  `optimize` an unconditional refill ... or trigger a refill only on an unmet configured panel
  limit". CLAUDE.md lists "frontier refill on `optimize`" as off by default and says "Only
  `plan-pool` advances the frontier". The `>= target_size` qualification was added on 2026-09-21
  (f86ec94), two days after that measurement.
- **Evidence**: `refill.py` (stub optimizer that returns one primer, stub inventory source, no
  limits configured, request size 4): `pool sizes the optimizer was run on: [2, 4, 6] advances: 2`,
  stop reason `inventory_exhausted`. In the 45 recorded diversity-baseline optimize runs
  `frontier_refills` is 0 in every summary, so the trigger did not fire there (panels were full
  size at n = 6/12/24).
- **Reaches default path?** Yes, conditionally: default `optimize` with an inventory, when the
  opening frontier yields a panel shorter than requested (dimer saturation at larger n, a small
  target, Stage 1 exhausting reachable bins) or a configured limit fails. Best attempt is kept by
  `(valid, -shortfall, coverage, -host sites)`, so a wider pool usually wins.
- **Remedy**: either restrict `assess` on the `optimize` path to configured-limit violations, or
  pass `max_frontier_refills=0` for `optimize` unless asked; record the decision either way.
- **Changes delivered panels if fixed?** Only on runs where the trigger fires; then yes.

### O3 (P2) The default swap refinement sees only a prefix of the pool

- **File:line**: `panel_refinement.py:82-92` calls `refine_by_swaps` with no bins and no
  `objective_scan_width`, so the unbounded loop at `swap_refinement.py:513-560` runs. Its
  `evaluations` counter is cumulative across rounds and is incremented for every
  (incoming, outgoing) pair in pool order, including pairs the dimer screen rejects.
- **What the code assumes**: `swap_max_evaluations` (10,000) bounds a local search. In practice
  one round costs `len(pool) x panel_size` evaluations, so with 2,000 candidates and 12 primers
  (24,000 pairs) the first round stops after the first ~833 candidates and at most one swap is
  made. `_ranked_admissible_pairs`' own docstring (swap_refinement.py:183-190) states that letting
  `max_evaluations` cut the pass short "would rank a prefix of the pool and reintroduce the
  blindness"; the default path does exactly that.
- **Evidence**: `swap_prefix.py` (12-primer panel, 2,000-candidate pool, best candidate last):
  `10000 swaps 1 evals 10000 evaluation_limit found C1999: False`;
  `30000 swaps 2 evals 30000 evaluation_limit found C1999: True`. Consistent with the recorded
  wMel/Drosophila n=12 run "finishes its 10,000 and finds one swap"
  (2026-12-23 record).
- **Reaches default path?** Yes: `run_panel_search` -> `_run_panel_stages` -> `refine_result` after
  every method, `refine=True` by default.
- **Remedy**: use the bounded scan (bins + `objective_scan_width`) on this stage, or count only
  objective evaluations and reset per round; at minimum report `pairs_considered / (pool x panel)`.
- **Changes delivered panels if fixed?** Likely yes on pools above ~10,000/n candidates; not
  measured.

### O4 (P2) Ensemble winner rule differs from the documented one

- **File:line**: `unified_optimizer.py:220-224` builds `shared_objective` with
  `objective_for_optimizer`, which never returns None for a `BaseOptimizer`
  (`panel_refinement.py:10-53`); `ensemble_comparison.py:28-40` then ranks
  `(no failed constraints, -shortfall, coverage, -total_bg_sites, -size, name)`. The
  `normalized_score` branch (line 41-46) is reached only by library optimizers without
  `compute_metrics`.
- **What the documentation assumes**: CLAUDE.md ("keeps the best by `normalized_score`, then smaller
  set, then method name"; "`--application` ... weights the ensemble winner") and
  implementation-notes.md:528, 1910-1921.
- **Evidence**: `ensemble_rank.py` (method a: effective coverage 0.60, 900 host sites; method b:
  0.55, 10 host sites): `clinical normalized: {'a': 0.542, 'b': 0.865} | winner without objective: b
  | winner with objective (CLI path): a`; same winner `a` under `metagenomics`. The verbose log line
  (unified_optimizer.py:292-297) then prints the winner's `normalized_score` beside rows that may
  score higher.
- **Reaches default path?** No (`ensemble` only).
- **Remedy**: decide which rule is intended; update CLAUDE.md/implementation-notes or route
  `--application` into the rank; label the log line with the rule actually used.
- **Changes delivered panels if fixed?** Only if the rule changes; documentation fix changes none.

### O5 (P2) `clique` is not reproducible across processes when `max_cliques` binds

- **File:line**: `clique_optimizer.py:175-243`. `nx.find_cliques` iterates sets of string nodes, so
  clique order and clique member order depend on `PYTHONHASHSEED`. Enumeration stops at
  `max_cliques` (10,000), so WHICH subsets are enumerated differs between processes; ranking by
  `_score_set` (stable sort, ties keep enumeration order) and the top-100 `normalized_score`
  re-score then choose from different sets.
- **Evidence**: `clique_det.py` (80 random 10-mers, target 6, `max_cliques=500`), run under
  `PYTHONHASHSEED` 1-4: the hash of the sorted SET of enumerated subsets differs every time
  (`b467ffb914`, `e110abfcfd`, `7f978dbd3e`, `22358ab341`). The end-to-end delivered panel was not
  run (needs a position cache); the enumerated candidate set alone differs.
- **Record**: `2026-10-26-stage2-determinism.md` lists `clique` as "not audited for its own
  nondeterminism". Not previously recorded.
- **Reaches default path?** No.
- **Remedy**: build the graph and enumerate in a canonical order (e.g. sort neighbours, or
  enumerate with a deterministic Bron-Kerbosch over sorted node indices), and sort each clique
  before `combinations`.
- **Changes delivered panels if fixed?** It makes them repeatable; which panel is not determined.

### O6 (P3) Re-verification of "six meanings of coverage, three compared against 0.95"

Current state:
- `dominating_set_adapter.py:191-193`: PARTIAL when `result["coverage"] < 0.95` -- now binned
  DIRECTIONAL coverage over GENOME bins (`_genome_fraction`, not reachable bins as item 14 said).
  `score` is that binned figure.
- `hybrid_optimizer.py:1278-1282`: pruning floor is now RELATIVE
  (`current - min_coverage_drop`, 0.05), absolute 0.95 only with `absolute_coverage_floor=True`.
- `clique_optimizer.py:564-566`: PARTIAL when `fg_coverage < 0.5` (a fourth threshold).
- `hybrid` PARTIAL is size-based only.
- `background_aware_optimizer.py:15-18` header still says "Holds coverage above
  `min_coverage_threshold` during pruning (default 0.95)" and "10-20x reduction in background
  binding"; the recorded effect is 7-35% fewer host sites (`stage2_ranking.py:94-110`). Wrong as
  documentation.
- Status labels do not gate anything on the `run_panel_search` path (SUCCESS and PARTIAL both
  proceed), so this is a labelling inconsistency, not a selection defect.
- Remedy: update the header; state in the summary which quantity each status was judged on.

### O7 (P3) `dimer_penalty` is inert on `hybrid` and `background-aware`

- `hybrid_optimizer.py:335-347` passes `dimer_penalty` only to `build_unread_network_optimizer`
  (selection_weights.py:142-165: "The `NetworkOptimizer` a `HybridOptimizer` builds and never
  calls"). `_network_refine` and the Stage-2 ranking take no dimer term.
- `unified_optimizer.py:542-547` lists only `tm_weight` and `uniformity_weight` as inert on
  `hybrid`, so `_selection_weight_note` logs `dimer_penalty` as applied; the docstring at
  `hybrid_optimizer.py:240-242` calls it "the only dimer consideration in Stage-2";
  `warn_about_inert_selection_weights` does not mention it.
- `selection_weights_are_inert_2026-09-21.md` measured `tm_weight` and `uniformity_weight` only.
- No panel effect (Stage 2 only removes from a Stage-1 set that was dimer-screened). Remedy: add
  `dimer_penalty` to `_WEIGHTS_INERT_ON` for both methods and correct the docstring.

### O8 (P3) The Stage-1 floor on the CLI path compares effective coverage

- `_dispatch_optimizer` (unified_optimizer.py:769) and `_run_panel_stages` (optimization_service.py
  :325) call `objective_for_optimizer` before `optimizer.optimize`, which attaches `pool_objective`
  to the wrapper and the inner `HybridOptimizer` (`attach_search_config`). `_floor_axes`
  (hybrid_optimizer.py:1003-1015) then uses `(-shortfall, objective.coverage)`, i.e. occupancy-
  weighted coverage, not `_calculate_coverage`. The docstring there and CLAUDE.md ("a run with no
  objective and no Tm term stays on the single coverage axis") describe the library path, not the
  CLI path. With no limits `shortfall` is 0, so this is a one-axis floor on effective coverage.
- Arguably the better behaviour (floor on the accepted metric). Documentation only.

### O9 (P3) `normalized_score` with no background, and with custom weights

- `selectivity_from_loads` returns `MAX_SELECTIVITY` (1e6) when the background load is 0, including
  when there is no background genome; `panel_score.py:150-153` maps it to `sel = 1.0`.
- `nscore.py`: host-free panel 0.765; the same panel at selectivity ratio 10 against a host 0.6209;
  `PrimerSetMetrics.empty()` 0.10 (documented); `coverage_w=1, selectivity_w=1` gives 1.79, so the
  "[0,1]" claim holds only for the shipped weight sets (all five presets sum to 1.0, verified).
- Within one run every method shares the background, so ranking is unaffected; the absolute figure
  written to the summary for a host-free run includes 0.30 for an unmeasured quantity. The report
  already renders the sentinel as "no background binding detected" (tier-2 sweep item 9); the
  score is not covered by that fix.
- Remedy: score selectivity as None/excluded (renormalising weights) when no background exists;
  normalise weights in `normalized_panel_score`.

### O10 (P3) Smaller items

- **bg_coverage 0.0 vs None**: `base_optimizer.compute_metrics` (line ~1150) sets `bg_coverage=0.0`
  with no background; `pool_metrics.compute_pool_metrics` sets None for the same case. Two
  evaluators disagree on absence; the summary carries 0.0.
- **Dimer-risk fallback**: `base_optimizer._estimate_dimer_risk` returns a fabricated 0.1 on
  `ImportError` (line 1519-1521). Unreachable in practice (module is in-package); should raise.
- **"Stage 1 stops at the coverage target"** (CLAUDE.md "Choosing the set size",
  panel_evaluation.py:234-236, 2026-09-23 record): no production caller passes `min_coverage` to
  `optimize_greedy` (grep finds none). Stage 1 stops when every REACHABLE bin is covered, when no
  candidate adds a bin, or at its size budget. The documented behaviour should say that.
- **ILP budget semantics**: `_solve_max_coverage` constrains `sum x <= max_primers` INCLUDING fixed
  primers (dominating_set_optimizer.py:1199-1202), while the greedy's `max_primers` counts new
  primers only; the ILP also ignores `max_dimer_dg`. No production caller (grep), HiGHS-only.
- **`score` semantics**: `refine_result`, `repair_result` and `reduce_result` overwrite `score`
  with `normalized_score()` when they change the panel; otherwise `hybrid`'s `score` is predicted
  amplification. The same field means different things depending on whether a later stage moved.
- **Dense-matrix blind spot**: `refine_result` builds its screen over
  `filter_self_dimers(result.primers + candidates)`; a FIXED primer that fails the self-dimer
  screen (fixed primers are exempt in `screen_supplied_candidates`) is not indexed, and
  `DimerMatrix.dimerises` treats it as compatible (pool <= 4,000 only). On `optimize` the final
  `dimer_validation_issue` would still block such a pair; other front ends not checked.
- **Delivered-panel dg check**: `dimer_validation_issue` checks `max_dimer_bp` only; a
  `max_dimer_dg` violation is marked PARTIAL with "dimer constraint" by `run_panel_search` but is
  not blocking. Deliberate (`panel_evaluation.py:265-273`), reachable only with
  `allow_dimer_relaxation=true` or a method that ignores dg, and per the schema the dg floor rejects
  nothing at `max_dimer_bp` 3. Noted, not a defect.
- **k-mer count caches**: `load_kmer_counts` (lru_cache) and `_POOL_COUNTS` are keyed on
  `(prefix, k)` and never invalidated in the package (`forget_pool_counts` has no caller). Content
  is condition-independent, so only a table rewritten in the same process would be served stale.

## 3. Re-verification of prior open items in this area

| Item | Status | Evidence |
|---|---|---|
| 14. Six meanings of coverage, three compared against 0.95 | **Changed, still partly open** | Adapter PARTIAL now on binned directional GENOME-bin coverage (was reachable bins); pruning floor now relative 0.05 (absolute 0.95 opt-in); clique adds a 0.5 threshold on `fg_coverage`; background-aware header still claims a 0.95 floor (O6). |
| 15. Selection reach vs reporting reach; override reaches only one | **Partly fixed** | `--coverage-reach`/`coverage_reach` now reaches per-target recomputation: `run_optimization` passes `extension=extension_reach` (resolved from the override, coverage.py:698-701) to `attach_per_target`. The two-reach split (`fg_coverage` at ~3 kb, `headline_coverage` at product reach ~10 kb) remains by design. Neither reach measured against sequencing depth (no BAM). |
| Stage-1 geometry differs from scoring | Recorded, unchanged | `2026-09-23-stage-one-alignment.md`; Stage 1 still directional binned (`add_primer_coverage` strand branch), scoring symmetric. |
| Swap refinement stopping on a clock | Recorded; clock no longer binds on D3 | Memory note and 2026-12-24 record. O3 is a different property of the same stage (evaluation count covers a pool prefix). |

Items 10-13 and 16-20 are chemistry items outside this area.

## 4. Verified correct (with source)

- **Dense vs lazy dimer screen** (`dimer_matrix.build` vs `dimer.is_dimer_fast`): the t-mer
  reformulation (t = max_dimer_bp + 1) is exact over ACGT; conservative on ambiguity codes;
  `tests/test_dimer_matrix_matches_is_dimer_fast.py` pins it. `dimer_screen` sends any `max_dimer_dg`,
  any pool above 4,000 and any unrepresentable threshold to the pairwise screen, so the 4,000
  threshold changes cost, not answers. Clique's `heterodimer_matrix_fast` uses the same
  `is_dimer_fast` rule. Source: code reading.
- **Greedy set cover determinism**: scan order is the caller's input order
  (`_deterministic_scan_order`), ties keep the first, the ordered pick list is returned; redundancy
  rule off (1.0) after measurement; dimer guard precedes the fallback; relaxation lifts the screen
  for one pick only and is off by default.
- **num_primers is never exceeded on the `run_panel_search` path**: `check()` raises on a panel
  larger than `target_size` (optimization_service.py:331-341); `OptimizationRequest` refuses fixed
  primers above the size; repair refuses a larger panel.
- **Swap acceptance**: steepest-ascent, strictly-better lexicographic `(-shortfall, coverage,
  -host sites)`; incumbent kept; a feasible panel is never traded for an infeasible one;
  `refine_result` and `repair_result` re-check limits, self-dimers and pairwise dimers (bp and dg at
  the reaction temperature) before accepting.
- **Repair is bounded and never delivered as qualified on failure**: swap (`swap_max_evaluations`,
  `swap_max_seconds`) then beam (`beam_max_evaluations` or the swap budget); returns its input if
  unresolved; `limit_violation_issue` is `level: error` and in `BLOCKING_VALIDATOR_CODES`.
- **reduce_result** keeps removals already accepted when the shared allowance runs out.
- **Stage-2 connectivity** is seeded (`stage2_connectivity.py:95`, `RandomState(seed)`).
- **Delivered-panel bp check** runs on the final panel of every method on `optimize`
  (`unified_optimizer.py:1257-1265`) and is blocking.
- **prefetch_pool_counts**: a form outside the fetch loads the whole table and is answered from it
  (`_PoolCounts.get`), never 0; a missing table is skipped at prefetch and raises at lookup.
- **PositionCache**: keys `(prefix, primer, strand)` (primer length carries k); `release` makes
  later lookups raise rather than return empty; `load` drops the memoised `'both'` entry; unknown
  strand vocabulary raises.
- **PoolObjective cache** keyed on the sorted panel, per instance; `LazyDimerCompatibility` cache
  per instance at one temperature. No module-level cache keyed without reaction conditions was
  found among the optimisation modules (thermodynamics' lru_caches key on sequence for
  condition-free dH/dS; left to the thermodynamics reviewer).
- **Interval coverage** (`coverage._covered_bases`): union length by sorted starts and running max
  end, O(S log S), exact against the bitmap per its test. **Occupancy-weighted coverage**: per-primer
  merged windows, log-space difference array, theta >= 1 handled.
- **ILP**: max-coverage formulation `max sum w_b y_b, y_b <= sum x_i, sum x_i <= S` is correct; HiGHS
  preferred, CBC refused unless `NEOSWGA_ALLOW_CBC=1`; timeout returns incumbent with
  `proven_optimal` False. No production caller.
- **normalized_score**: all five weight presets sum to 1.0; each component is clamped to [0,1];
  `_gini` over gaps cannot return NaN (empty -> 1.0, zero total -> 0.0).

## 5. Not determined

- Whether fixing O1 improves delivered panels overall: measured on one pair (wMel, no host, no
  post-swap) with mixed sign. Settle by running full `optimize` with the fix on D3 (both hosts) and
  two other diversity-panel pairs at n = 6/12/24 and comparing effective coverage and density.
- How often O2 fires at the sizes users request: not observed in the 45 recorded runs. Settle by
  counting `frontier_refills > 0` across a size sweep including n >= 30 at `max_dimer_bp` 3.
- Whether O3's prefix truncation changes panels materially: settle by rerunning a recorded design
  with `swap_max_evaluations` raised to `pool x n x 3` and comparing.
- O5 end to end: the enumerated set differs across hash seeds; the delivered clique panel was not
  run under several seeds.
- Directional vs symmetric Stage-1 geometry remains a recorded, deliberately unresolved trade-off.
