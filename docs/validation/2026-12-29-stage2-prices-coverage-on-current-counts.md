# Stage 2 prices a removal on the bins the remaining primers cover

Measured 29 December 2026 on this machine (Apple silicon, 18 GB), branch
`fix/stage2-bin-counter` against `main` at `b3b3135`. Audit finding O1 in
[the 2026-12-29 audit](2026-12-29-chemistry-and-optimisation-audit.md).

## The defect

`HybridOptimizer._network_refine` reduces the Stage-1 set to the requested
size by removing one primer at a time. Each candidate removal is ranked on the
network score, the number of coverage bins only that primer covers, and,
optionally, host sites and Tm. The coverage cost comes from a per-bin count
built once by `_bin_occupancy`, which keys each bin on its coordinates
(`_bin_key`: chromosome, start, end).

After a removal the code decremented the count with the region object rather
than its key. `Counter` answers a missing key with 0, so `bin_counts[b] -= 1`
created the key at -1, and the next line deleted it. The coordinate-keyed count
never went down. From the second removal on, every candidate was priced on the
opening panel. A primer whose only partner on a region had just been removed
still looked free to drop.

The fix decrements by `_bin_key(b)`.

## Synthetic case

`tests/test_stage2_prices_coverage_on_current_counts.py` uses four primers in
two pairs. Within each pair both primers bind the same two sites. The network
axis is held constant, so the coverage cost alone decides. Reducing to two:

| | kept | binned coverage |
|---|---|---|
| before | both primers of one pair | 0.0524 |
| after | one primer from each pair | 0.1049 (no loss) |

Both tests fail on `main` and pass with the fix.

## Default run, wMel against *Drosophila*

The design is k=12, phi29 at 30 C, `hybrid`, `max_sets` 1, with a pool of
2,000 candidates. It was rebuilt for this measurement with `filter` and
`prepare-candidates` from the existing k-mer tables, because the older
prepared indexes carry no reference digest and `optimize` refuses them.

Each run used `scripts/benchmarking/time_default_optimize.py`, once per
invocation, with `main` imported from a worktree. Each arm ran twice,
interleaved as main, fix, main, fix. Each arm delivered the same panel both
times. Every refinement stopped on `evaluation_limit` after 10,000
evaluations. The panels were then scored with `neoswga evaluate-set
--primers-file ... -j params.json`.

| n | arm | fg_coverage | target sites | host sites | host sites/Mb | host coverage | selectivity ratio | max gap (bp) | gap Gini |
|---|---|---|---|---|---|---|---|---|---|
| 6 | main | 0.6569 | 412 | 90 | 0.626 | 0.0037 | 4.58 | 66,194 | 0.7245 |
| 6 | fix | 0.6520 | 452 | 75 | 0.522 | 0.0030 | 6.03 | 66,194 | 0.7517 |
| 12 | main | 0.7381 | 515 | 141 | 0.981 | 0.0058 | 3.65 | 29,727 | 0.7217 |
| 12 | fix | 0.7347 | 516 | 147 | 1.023 | 0.0060 | 3.51 | 28,171 | 0.7238 |
| 24 | main | 0.7792 | 711 | 264 | 1.837 | 0.0107 | 2.69 | 21,935 | 0.7657 |
| 24 | fix | 0.7951 | 709 | 241 | 1.677 | 0.0099 | 2.94 | 21,704 | 0.7593 |

Panel overlap (Jaccard) between arms is 0.71, 0.85 and 0.66 at 6, 12 and 24
primers. Wall time is unchanged (8.3-9.2 s at n = 6 and 12, 13.3-15.9 s at
n = 24).

## Reading

- The fix is a correctness repair. The removal criterion now measures what its
  comment says it measures. That is the reason for the change, not the figures
  above.
- On this one pair the effect on delivered panels is mixed in sign:
  - n = 24: better on both axes (+0.016 coverage, 23 fewer host sites).
  - n = 6: trades 0.005 coverage for 15 fewer host sites.
  - n = 12: slightly worse on both (-0.003 coverage, 6 more host sites).
- One target-host pair is not evidence that the corrected criterion delivers
  better panels in general. The swap refinement runs after Stage 2 on the
  default path, and it changes the panel in every run here. Some of the
  difference may therefore come from where the swap search started, not from
  the Stage-2 choice itself.
- Recorded figures for `hybrid` panels made before this change come from the
  stale criterion. That includes the 0.7381 coverage at n = 12 in the
  2026-12-23 record, which this run reproduces on `main`.

## Reproducing

```
# from a data_dir after count-kmers, filter and prepare-candidates
PYTHONPATH=<checkout> python scripts/benchmarking/time_default_optimize.py \
    <data_dir> <params_with_num_primers_N.json> 1 <out.jsonl>
neoswga evaluate-set --primers-file <set0.txt> -j <params.json> -o <out_dir>
```
