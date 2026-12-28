# The occupancy path fetches its pool's counts instead of loading each table

Measured 24 December 2026 on this machine (Apple silicon, 18 GB), KMC 3.2.4 on
PATH, branch `perf/background-counts-for-the-pool` against `main` at
`f85fa1c`. Known Issue 3.

## The change

`mismatch_counts.load_kmer_counts` built a dict of every k-mer in a table so
that `mismatch_class_counts` could look up a primer's exact form and its
mismatch neighbours. On the wMel/*Drosophila* default run that is
8,300,897 entries for the host's 12-mer table. The 2026-11-02 record
([what a design reads](2026-11-02-what-a-design-reads-of-a-background-table.md))
found that a design reads about 0.2% of it, and that a per-call
`counts_for` would be far too slow on a path that makes tens of thousands of
calls.

The change follows that record's recommendation. It is a per-(prefix, k) cache
that is filled in batches and refuses to invent zeros:

- `prefetch_pool_counts(prefixes, primers, max_mismatches)` asks each table,
  in one `kmer_tables.counts_for` per (prefix, k), for every canonical form the
  primers can need: their own form and their neighbours up to `max_mismatches`.
  A form already fetched is not asked again.
- `site_counts(prefix, k)` returns those counts when they exist, behind a
  dict's `.get`, and otherwise the whole table as before. A form outside the
  fetched set loads the whole table once and is answered from it. A form
  nobody asked about is never answered 0.
- The readers that looked counts up (`mismatch_class_counts`,
  `mismatch_sites.neighbour_sites`, `position_dependent_site_load`) now go
  through `site_counts`. `load_kmer_counts` itself is unchanged and still
  returns the whole table, which the chr21 validation tests rely on.
- `optimize` fetches in `optimization_service.run_panel_search`, which
  every method and every ensemble member goes through. It fetches the opening
  pool and its fixed primers there, and again in `prepare`, which every
  widened frontier passes through. A first version fetched only
  the opening pool. On the plasmid example the frontier then widened four
  times (37 to 592 candidates) and the run still loaded whole tables 1,110
  times; `tests/test_background_counts_are_fetched_for_the_pool.py` pins the
  version that follows the pool.

Nothing is fetched when there is no background genome: `_effective_site_load`
reads no table then.

## Default run, wMel against *Drosophila*

`scripts/benchmarking/time_default_optimize.py` on the prepared k=12
directory (12 primers, `max_sets` 1), one run per invocation so that each
peak RSS belongs to one process. Before and after were interleaved, three of
each, `main` imported from a worktree:

| | wall | Stage-1 selection | refinement | peak RSS |
|---|---|---|---|---|
| before | 13.01, 12.05, 11.70 s | 6.95, 6.61, 6.49 s | 3.91, 3.94, 3.67 s | 1.22, 1.15, 1.38 GB |
| after | 7.95, 8.04, 7.89 s | 2.02, 1.92, 2.01 s | 3.65, 3.93, 3.67 s | 0.43, 0.43, 0.43 GB |

The saving is in Stage-1 selection, where the first site-load evaluation used
to load both tables. Refinement already ran on cached tables and is unchanged.
Every run stopped on `evaluation_limit` after 10,000 evaluations.

**The result is identical.** Set 0 is the same 12 primers in all six runs, and
the coverage line reads 0.7381 symmetric, 0.5947 directional. One further
pair kept its outputs: `step4_improved_df.csv` is byte-identical, and of the
302 fields of `step4_improved_df_summary.json` the only four that differ are
stage timings.

The table above was measured with the opening-pool fetch in
`run_optimization`. It was then moved into `run_panel_search`, so that
`unified_optimizer.py` kept the headroom its size ratchet requires. Three
further runs afterwards took 7.24, 8.87 and 9.80 s, at 0.43 GB each, with the
CSV byte-identical to `main`'s. The spread is load from other processes: the
load average was 7.5 to 16, and refinement, which this change does not touch,
varied from 3.4 to 4.4 s across the same runs.

## One fetch against one whole load

`scripts/benchmarking/time_pool_count_fetch.py <prefix> 12`: 2,000 random
12-mers at `max_mismatches` 1 need 73,640 canonical forms.

| *Drosophila* 12-mer table | batched fetch | whole load | entries | disagreeing forms |
|---|---|---|---|---|
| KMC database | 0.34 s | 4.78 s | 8,300,897 | 0 |
| jellyfish text table | 1.75 s | 3.96 s | 8,300,897 | 0 |

A KMC database is answered by intersection. A text table is answered by one
streaming scan, which keeps only the requested forms.

## Costs and limits

- **A widening run on text tables can cost more time than before.** It still
  uses less memory. Each widened frontier fetches only its new forms, but on a
  text table every fetch is a full scan: about 1.75 s for this host, against
  one cached 3.96 s load before. A run that widens more than once pays the
  difference. The default `first_feasible` policy widens only when the opening
  frontier does not qualify, and on this pair it did not widen. With KMC, the
  default when installed, a fetch costs 0.34 s.
- **A primer outside every fetched pool is still counted exactly**, from the
  whole table, at the old cost. `plan-pool`, `evaluate-set`, the condition
  sweep and the filter's occupancy ranking do not fetch, so they behave as
  before. *Correction, 2026-12-28:* `plan-pool` does fetch, through
  `run_panel_search`, and loaded no whole table when measured. `evaluate-set`,
  `improve-set` and the condition sweep were changed to fetch on that date
  ([an evaluated set fetches only its counts](2026-12-28-an-evaluated-set-fetches-only-its-counts.md)).
- **The fetched counts persist for the process**, like the whole-table cache
  they sit beside. `forget_pool_counts()` drops them.

## Scope of the claim

One target and host pair, one panel size, one k, `max_mismatches` 1, the
`hybrid` method, the uniform mismatch model. Exactness is shown on this run
(the CSV and every non-timing summary field), on the plasmid example end to
end, and in the unit tests at `max_mismatches` 0, 1 and 2, for a primer
outside the pool, for a deeper lookup than was fetched, and for the
position-dependent model. The memory figure is peak RSS for the whole
`optimize` process, not the table alone. No host-genome-scale run (hg38) was
made.
