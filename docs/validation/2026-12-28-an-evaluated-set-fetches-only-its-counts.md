# Commands that weigh one primer set fetch its counts instead of loading each table

Measured 28 December 2026 on this machine (Apple silicon, 18 GB), branch
`perf/fetch-counts-for-evaluated-sets` against `main` at `fe1f578`. The
tables are jellyfish-format text tables (`examples/wolbachia_pool_design/work`,
copied to a scratch directory so no run writes into it). Known Issue 3.

## What was left after 2026-12-24

The 2026-12-24 record
([background counts fetched for the pool](2026-12-24-background-counts-fetched-for-the-pool.md))
made `optimize` fetch only the background counts its candidate pool can need.
It listed `plan-pool`, `evaluate-set`, the condition sweep and the filter's
occupancy ranking as still loading whole tables. Each was checked with
`scripts/benchmarking/count_whole_table_loads.py`, which wraps
`mismatch_counts.load_kmer_counts` and reports every whole-table load a
command makes.

| Command on `main` | Whole-table loads | Time in them | Wall | Peak RSS |
|---|---|---|---|---|
| `evaluate-set`, six primers | 2 (wMel, *Drosophila*) | 4.2-4.6 s | 4.4-5.2 s | 1.1-1.2 GB |
| `optimize-conditions` with a set and a background (the condition sweep) | 2 | 3.9-5.5 s | 4.1-5.8 s | 0.75-1.23 GB |
| `improve-set`, six primers, the 2,000-candidate pool | 2 | 4.0 s | 45.9 s | 1.16 GB |
| `plan-pool`, sizes 4-8, one coverage target, `hybrid` | 0 | - | 39.3 s | 0.42 GB |

`plan-pool` did not need the change: it reaches the occupancy path through
`optimization_service.run_panel_search`, which has fetched its pool since
2026-12-24, and the run held 137,714 fetched counts. The 2026-12-24 list was
wrong about it. `--design-grid` runs `plan_pool` once per grid point through the
same function. That was read in the code, not measured.

The *Drosophila* table is 8,300,897 entries. A six-primer set at one mismatch
needs 444 of them, over both prefixes.

## The change

Each of the four callers that weighs a known set now calls
`mismatch_counts.prefetch_pool_counts` with that set before its first site
load:

- `condition_sweep.sweep_conditions`, once before the grid, since every grid
  point weighs the same set at the same mismatch depth;
- `cli.evaluate._occupancy_selectivity`, the pooled occupancy selectivity
  `evaluate-set` reports;
- `reference_panel_evaluation.PanelSources.weighted_load`, the per-reference
  weighted load `evaluate-set` and `improve-set` report;
- `set_improvement._Evaluator.fetch_counts`, called once by `improve_set` with
  the set and every candidate that passed the hard screens, next to the
  existing single read of positions. Without it, each `full` evaluation of a
  panel holding a new candidate would fetch that candidate's forms in a
  separate pass over every table, and a jellyfish text table is answered by
  streaming the whole file. `_Evaluator` now passes its depth
  (`max_mismatches = 1`, the default `evaluate_reference_panel` had been
  called with) explicitly, so the fetch and the evaluation cannot use
  different depths.

`site_counts` is unchanged. A form outside the fetched set still loads the
whole table and is answered from it, never with 0. A missing table is skipped
by the fetch and still raises where the lookup needs it, as before.

## Measurements

Three alternating runs of each command, `main` then branch, load average
3.2-4.6.

| Command | Wall, `main` | Wall, branch | Peak RSS, `main` | Peak RSS, branch | Output |
|---|---|---|---|---|---|
| `evaluate-set` | 4.39, 5.20, 4.70 s | 1.68, 1.82, 1.75 s | 1.12-1.24 GB | 0.25-0.29 GB | `evaluation.json` byte-identical, every run |
| condition sweep | 4.06, 5.81, 4.96 s | 1.58, 1.66, 1.66 s | 0.75-1.23 GB | 0.10 GB | `condition_sweep.json` byte-identical, every run |
| `improve-set` (one run each) | 45.86 s | 41.67 s | 1.16 GB | 0.34 GB | `improvement_report.json` byte-identical |

On the branch none of the four commands loads a whole table. The fetch for
`evaluate-set` and the sweep holds 444 counts and `improve-set` holds 71,366.
What remains of the evaluate-set and sweep wall time is mostly the one
streaming pass over the *Drosophila* text table that answers the fetch. A KMC
database answers the same fetch by intersection; the 2026-12-24 record measured
that at 0.34 s against 4.78 s for a whole load, but it was not re-measured
for these commands.

The peak-RSS range on `main` for the sweep (0.75-1.23 GB) reflects macOS memory
compression between runs rather than a difference in what was loaded: every
`main` run loaded the same two tables.

## What still loads whole tables

The filter step's occupancy ranking (`pipeline._occupancy_ratio_column`) still
loads both tables whole. It ranks up to 50,000 candidates
(`DEFAULT_OCCUPANCY_SHORTLIST`). At 37 forms each at one mismatch, that is up
to about 1.85 million forms, a fifth of the *Drosophila* table, so a batched
fetch would buy much less there than for a set of six. That was not measured,
and that path is unchanged.

## Tests

`tests/test_an_evaluated_set_fetches_only_its_counts.py`, seven tests, each
comparing against a run with the fetch replaced by a no-op so every count comes
from a whole table:

- the condition sweep, the evaluate-set occupancy selectivity, and a
  reference's weighted load at mismatch depths 0, 1 and 2 return equal results
  and read no whole table;
- `improve_set` returns an equal report, reads no whole table, and fetches
  exactly once per reference. Before `fetch_counts`, it fetched three times per
  reference on that fixture;
- a missing table still gives `_occupancy_selectivity`'s documented `None`.

All five comparisons, and the `improve_set` fetch count, failed on the
unchanged code; the equality assertions passed there, so the change moves
reads and not results.

## Re-running

```bash
python scripts/benchmarking/count_whole_table_loads.py evaluate-set \
    -j params.json --primers <primers> -o out
python scripts/benchmarking/count_whole_table_loads.py optimize-conditions \
    --fg <data_dir>/wmel --bg <data_dir>/drosophila --primers <primers> -o out
python scripts/benchmarking/count_whole_table_loads.py improve-set \
    -j params.json --primers <primers> -o out
```

The six primers were the first six rows of the prepared `step3_df.csv`:
`CGCTAACACGTA TAGATCCCGCTA CGCTACGTGTTA GTATGACGGTTA CTAACACGTAGC CTACGTGTTAGC`.
To compare two checkouts, set `PYTHONPATH` to each in turn and run without
`python -I`, which ignores `PYTHONPATH`.
