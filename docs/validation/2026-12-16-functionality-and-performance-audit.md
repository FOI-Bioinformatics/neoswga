# A functionality and performance audit of 3.6.0

Date: 2026-12-16. Base: `49a16d9` (main after #154). Counter: jellyfish 2.3.1
(KMC3 is absent on this machine, so no timing here is comparable to the figures
in `docs/validation/kmer_counter_comparison_2026-09-25.md`).

## What was measured

The full suite in CI order (`pytest tests/ -p no:randomly -n 8 -m "not scale"`),
the blocking lint and type gates, and one real design: wMel (1.27 Mb) against
*Drosophila* (144 Mb), k=12, n=12, `hybrid`, in a fresh directory. The machine
was otherwise idle (57-63% memory free).

The run's delivered coverage is **0.7334 at 3 kb**, which is the figure this
repository already records for that panel, so the baseline describes the same
object earlier records do.

## Performance

| Step | Wall | Peak RSS |
|---|---|---|
| count-kmers | 13.1 s | 0.78 GB |
| filter | 75.4 s | 3.50 GB |
| prepare-candidates | 1.3 s | 0.11 GB |
| optimize | 82.3 s | 1.64 GB |

Two consecutive `hybrid` runs produced byte-identical `step2_df.csv` and
`step4_improved_df.csv`.

**Most of `optimize` produces sets nothing reads.** The same run with
`max_sets: 1` takes **22.9 s against 82.3 s**, and set 0 is byte-identical.
Under `cProfile`, `search_control.collect_alternative_sets` is 94 s of 133 s.
`export`, `interpret` and `report` all read set 0 by default (Known Issue 19),
so the default spends about 72% of the step on alternatives the default
consumers ignore.

Inside the search, `networkx.algebraic_connectivity` accounts for 55 s and
`add_edges_from` for 42 s of the profiled run; `network_optimizer.__hash__` is
called 163 million times.

`filter` holding 3.50 GB for a 144 Mb background is consistent with the 8.5 GB
recorded for hg38: memory, not time, is what bounds host-scale work here.

### Methods at n=12, one instance and one seed

| Method | Wall | fg_coverage | selectivity_density | max_gap |
|---|---|---|---|---|
| hybrid | 23 s | 0.7334 | 25.6 | 43.6 kb |
| dominating-set | 17 s | 0.7225 | 32.3 | 49.6 kb |
| clique | 22 s | 0.6072 | 33.7 | 112.8 kb |
| network | 25 s | 0.5620 | 38.8 | 66.5 kb |

`dominating-set` reached 98.5% of `hybrid`'s coverage at a higher selectivity
density and 74% of the cost. That agrees in direction with
[optimizer_cost_2026-09.md](optimizer_cost_2026-09.md) and
[pool_selection_audit_2026-09-18.md](pool_selection_audit_2026-09-18.md), but
one pair at one size and one seed cannot carry a default, so nothing here
changes one.

## Finding 1: `interpret` and `report` disagree about the same panel

On the same directory, same set 0:

| Command | Verdict |
|---|---|
| `interpret -d .` | Overall rating GOOD, "Ready for synthesis", "Order primers for experimental validation" |
| `report -d .` | Grade D (0.49/1.00), "OPTIMIZATION RECOMMENDED ... significant quality issues" |

Called on the rows `interpret` itself loaded:

```
coverage   -> 0.7334      enrichment -> None
dimer      -> 0.0         uniformity -> None
```

`ResultsInterpreter._calculate_uniformity` searches the keys `gini`,
`gini_index` and `uniformity`; step 4 writes `gap_gini` and
`coverage_uniformity`. `_calculate_enrichment` searches `enrichment`,
`enrichment_ratio`, `fg_bg_ratio`, then `fg_freq`/`bg_freq`; step 4 writes
`selectivity`, and the quantity `report` grades as enrichment is
`selectivity_density`, taken from the run summary
(`core/report/metrics.py:1320`). Both lookups miss, both assessment blocks are
skipped without a word, and the composite rating is formed from the two axes
that happened to match. The two that were dropped are the two that produced the
D: the report calls uniformity Critical at Gini 0.727 and enrichment
Acceptable at 26x.

The defect is one function away from its own precedent.
`_calculate_dimer_score` carries a comment recording that its key list missed
the column step 4 writes, so "the function returned None on every real run",
and that the unit tests did not catch it "because their fixture rows carry a
`dimer_score` column the pipeline never produces". That fixture still exists:
`tests/test_interpret_and_report_agree_with_export.py::_finished_run` writes
`gini`, `dimer_score`, `fg_freq` and `bg_freq`. Those names make both broken
lookups succeed, which is why a test written to assert that `interpret` and
`report` agree passes while they do not.

Consequence: the omission is silent and it reads as approval. A user who runs
`interpret` is told to order a panel the same run grades D.

## Finding 2: a modelled coverage substitute in the report path

`core/report/metrics.py:808-817` estimates coverage as
`n_primers x 30,000 bp / genome length` when no optimizer summary is found, and
logs it as an estimate. In this run the real metrics overrode it, and the
report's badge correctly read "Measured (3,000 bp reach) 73.3%". The fallback
is still a modelled number standing in for one that was not measured: on this
panel it would have returned 0.284 where the measurement is 0.733, which is the
difference between a Critical and an Acceptable coverage grade. Latent, not
active, and the class the project's own rule forbids.

## Finding 3: two test-design gaps

**The documentation sweep audits files git does not carry.**
`tests/test_docs_links_resolve.py` enumerates `_ROOT.rglob("*.md")`, which
includes gitignored and untracked documents. Five failures here are Markdown
links in local scratch plans under `.superpowers/sdd/` and one untracked file
in `docs/superpowers/plans/`, all citing audit documents that were never
written. None of those files exists in CI, so the test cannot be red there and
cannot be green here. The rule it enforces is deliberate and worth keeping -- a
link promises something a reader can follow now -- but its file list should be
what the repository carries.

**One order-dependent failure.**
`test_the_host_term_has_one_calibration.py::test_worst_case_with_background_aware_and_two_hosts_is_refused`
passes alone and fails after `tests/test_polymerase_defaults.py`.
`test_unknown_polymerase_falls_back_to_phi29_kmer_range` sets
`polymerase: custom_enzyme`, calls `get_params`, and skips on the `ValueError`
without restoring the globals, so the next test to build reaction conditions
fails on an enzyme no registry knows. Pre-existing and already on record.

Totals: 7,892 passed, 6 failed, 10 skipped. The skip count was 39 in November,
so no coverage was lost. black, isort, the blocking ruff rule list and the type
ratchet all pass; the ratchet reports four stale baseline entries, which it
deliberately does not block on because the count is valid only in the
environment that recorded it.

## What this audit does not establish

One genome pair, one panel size, one seed, one machine, and jellyfish rather
than KMC3. The method table above is a single instance. Nothing here was run
against a host-scale background, so the memory figures project rather than
measure. No finding in this record was reached by reading code alone; each was
reproduced, and Findings 1 and 2 were confirmed by calling the functions on the
run's own output.
