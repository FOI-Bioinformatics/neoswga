# A swap refinement that stops on its clock now says so

Recorded 24 December 2026. No panel changed and no bound was changed.

## What bounds the refinement

The swap refinement after Stage 1 (`swap_refinement.refine_by_swaps`) is
bounded twice: by `swap_max_evaluations` (10,000) and by `swap_max_seconds`
(10 s; a params.json key with no CLI flag). When the clock stops it first, the
delivered panel is whatever this machine reached in ten seconds. The same input
can then give a different panel on a faster, slower or busier machine.
[The 2026-12-23 record](2026-12-23-stage2-and-coverage-without-copies.md)
showed this directly. Making each evaluation cheaper changed the wMel/*Drosophila*
panel by one primer, because the refinement went from stopping on the clock
after about 670 evaluations to reaching the count.

## How often the recorded runs stopped on the clock

`scripts/benchmarking/refinement_stops_in_recorded_runs.py` over the
diversity baseline (`tests/validation/genomes/diversity_baseline`, gitignored)
reads the refinement stage of 45 runs: 29 stopped on `evaluation_limit`,
2 at a local optimum, and **14 on `time_limit`**:

| run | evaluations | seconds | 10,000 at that rate | recorded |
|---|---|---|---|---|
| `pools/C1__without_wolbachia_walbb__vs__drosophila n06` | 8,571 | 10.2 | 12 s | 2026-10-02 |
| `pools/C1__without_wolbachia_wbm__vs__drosophila n06` | 9,415 | 10.3 | 11 s | 2026-10-02 |
| `pools/C1__without_wolbachia_wpip__vs__drosophila n06` | 7,272 | 10.2 | 14 s | 2026-10-02 |
| `pools/D1__wolbachia__vs__lactobacillus n24` | 7,096 | 10.3 | 15 s | 2026-10-02 |
| `pools/D2__pooled__vs__drosophila n06` | 6,143 | 10.1 | 17 s | 2026-10-02 |
| `pools/D2__pooled__vs__lactobacillus n06` | 3,804 | 10.3 | 27 s | 2026-10-02 |
| `pools/D2__pooled__vs__lactobacillus n12` | 2,348 | 10.4 | 44 s | 2026-10-02 |
| `pools/D2__pooled__vs__lactobacillus n24` | 2,154 | 10.4 | 48 s | 2026-10-02 |
| `pools_aggregate_sum/D3__wolbachia__vs__lactobacillus+drosophila n06` | 360 | 10.5 | 291 s | 2026-11-08 |
| `pools_aggregate_sum/D3__wolbachia__vs__lactobacillus+drosophila n12` | 261 | 10.4 | 399 s | 2026-11-08 |
| `pools_aggregate_sum/D3__wolbachia__vs__lactobacillus+drosophila n24` | 532 | 10.5 | 197 s | 2026-11-08 |
| `pools_aggregate_worst-case/D3__wolbachia__vs__lactobacillus+drosophila n06` | 433 | 10.5 | 242 s | 2026-11-08 |
| `pools_aggregate_worst-case/D3__wolbachia__vs__lactobacillus+drosophila n12` | 251 | 10.4 | 414 s | 2026-11-08 |
| `pools_aggregate_worst-case/D3__wolbachia__vs__lactobacillus+drosophila n24` | 507 | 10.4 | 206 s | 2026-11-08 |

The "recorded" column is the summary file's modification date. Every one of
these was recorded before the Stage-2 and coverage speed-up (2026-12-23) and the
pool count fetch (2026-12-24), so today's evaluation rate is higher, by an
amount not measured here. The two-host D3 runs reached 251 to 532 evaluations.
At their recorded rate, 10,000 would have taken 197 to 414 s.

## What changed, and what did not

`refine_by_swaps` now logs a warning whenever the clock ended it. The warning
gives the evaluations reached against the limit, says the panel can differ on
another machine, and names `swap_max_seconds` as the key that lifts the
clock. Before this, the stop was visible only as `stop_reason: time_limit`
in the summary's stage history. The warning comes from the refinement itself,
so `optimize`, the `swap` Stage-2 method and `plan-pool` all report it.
Pinned by `tests/test_a_clock_stopped_refinement_says_so.py`.

**Not changed: which bound decides.** Letting the evaluation count alone decide
would make one input give one panel on any machine. But it would move the 14
panels above if they were re-run, and at the recorded rates it would add minutes
to each two-host refinement. That is a decision, and it needs a measurement this
record does not have: the cost of 10,000 evaluations on D3 on today's code, and
whether the D3 panels change when the clock is lifted. That measurement was held
back on 2026-12-24 because the machine was short of memory (11.6 GB wired, swap
6.4 of 7.2 GB used). It was made later the same day: see the last section.

## The D3 measurement, made later the same day

Run once memory had freed, on `main` at `46bea69`. The D3 directory was copied
from the baseline and its `params_n12.json` was given `max_sets` 1, with two
variants: `swap_max_seconds` 10 (shipped) and 2,000 (lifted). Each was run once
with `scripts/benchmarking/time_default_optimize.py <copy> <params> 1 <out>`.
The summary's `per_host` names both hosts, Lactobacillus and *Drosophila*.

| D3 n12 | refinement | evaluations | stop | wall |
|---|---|---|---|---|
| clock 10 s | 3.84 s | 10,000 | `evaluation_limit` | 12.3 s |
| clock 2,000 s | 3.77 s | 10,000 | `evaluation_limit` | 10.2 s |
| recorded 2026-11-08 | 10.4 s | 251 | `time_limit` | -- |

- **The clock no longer binds on D3.** Both runs reached the full count in under
  4 s, and their `step4_improved_df.csv` files are byte-identical. An evaluation
  costs about 0.38 ms against about 41 ms when D3 was recorded, roughly 100 times
  less, after the Stage-2 and coverage change (2026-12-23) and the pool count
  fetch (2026-12-24).
- **The recorded D3 panel differs from today's by one primer.** `CGGTAAATCTAA` is
  replaced by `CCTTACGTGAAC`, the same swap the 2026-12-23 change produced on
  wMel against *Drosophila*: the recorded run was stopped by the clock before
  it reached that swap.
- **Decision: both bounds are left as they are.** On this machine the slowest
  recorded case finishes its count with about 6 s to spare, so the 10 s clock
  acts as a safety ceiling rather than as the bound that decides. A machine more
  than about 2.5 times slower, or a much larger pool, would still reach it, and
  the warning above then says so. Raising the default is warranted if that
  warning appears in use.

One run of each variant, one panel size, one machine. The other 13
clock-stopped baseline runs were not re-run. Their recorded rates were all
faster than D3's, so they would be expected to reach the count as well, but
that was not measured.
