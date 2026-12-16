# The optimization methods on two pairs, three sizes and three seeds

2026-12-16. Script: `scripts/benchmarking/method_comparison.py`. Rows:
`docs/validation/2026-12-16-methods-on-two-pairs.rows.jsonl` (72 rows, one per
cell, every figure below is read from them).

## Question

An audit compared four methods on one design at one size (wMel against
*Drosophila*, k=12, n=12) and found `dominating-set` faster and more specific
than `hybrid` at nearly the same coverage. One instance is not a result. Does
that hold across panel sizes, seeds and a second genome pair? This record
decides nothing about the default. `hybrid` stays the default in this plan.

## What was run

- Pairs: wMel against *Drosophila* (1.27 Mb vs 143.7 Mb, one record vs 1,870)
  and Prevotella against human chr21 (3.17 Mb, 2 records vs 46.7 Mb).
- Sizes 6, 12, 24; seeds 1, 2, 3; methods `hybrid`, `dominating-set`,
  `network`, `clique`. The full 72-cell grid ran; nothing was reduced.
- Each cell is `neoswga optimize --seed S` on a copy of one prepared pool per
  pair, `max_sets: 1`, `cpus: 4`, phi29 at 30 C, k=12, the settings of the
  project's wMel pool (GC window = genome GC +/- 0.15). All 72 exited 0 and
  delivered the requested number of primers.
- Machine: macOS 26.2 arm64, 18 GB, Python 3.13.15. Counter: **jellyfish 2.3.1;
  KMC3 is absent**, so no timing here compares with recorded KMC3 figures.
  Pool preparation (not part of the cells): wMel/*Drosophila* `filter` 69 s,
  peak 2,984 MB; Prevotella/chr21 `filter` 117 s, peak 3,676 MB.

## Gate

This cell was run first, before the other 71, as a check that the harness
measures the repository's recorded object. The wMel/*Drosophila* n=12 `hybrid` cell gave `fg_coverage` 0.7334195 and
selectivity density 25.62, the recorded values. The freshly built
`step3_df.csv` was byte-identical to the one the audit ran on. The harness
measures the object this repository's records describe.

## Seeds

`optimize --seed` exists and reaches the run (the log reports it). Across the
three seeds, `hybrid`, `dominating-set` and `network` returned **identical
panel figures in every one of their 18 cells each**; they are deterministic
here, and their three seeds are three repeats of one result, not independent
replicates. A repeat of the gate cell gave the same figure. Only `clique`
varied with the seed. So for three of four methods the "spread across seeds" is
zero and says nothing about sampling variability; only `clique` has a spread.
That is a finding about this grid (seeded runs), not a claim about unseeded
runs of `clique`.

## Results

`dens` is `selectivity_density` (target binding load per base over host binding
load per base; higher is more specific). `cov` is `fg_coverage` at the
realistic reach (symmetric window). Wall time is the whole `optimize` process
and includes a fixed cost (not separated; `dominating-set` runs in 16.4-17.2 s at every size, which bounds it from above), so ratios between
methods overstate the difference in search cost. For `clique`: range over the
three seeds.

| pair | n | hybrid cov / dens / s | dominating-set cov / dens / s | network cov / dens / s | clique cov range / dens range |
|---|---|---|---|---|---|
| wMel/Dros | 6 | 0.6494 / 37.2 / 18.7 | 0.6478 / 44.3 / 16.4 | 0.5190 / 31.5 / 18.6 | 0.556-0.589 / 24.7-30.4 |
| wMel/Dros | 12 | 0.7334 / 25.6 / 21.4 | 0.7225 / 32.3 / 16.4 | 0.5620 / 38.8 / 23.0 | 0.523-0.600 / 19.3-26.5 |
| wMel/Dros | 24 | 0.7792 / 19.7 / 49.7 | 0.7792 / 19.7 / 16.6 | 0.6522 / 28.7 / 32.9 | 0.636-0.664 / 27.5-32.5 |
| Prev/chr21 | 6 | 0.4182 / 30.1 / 17.9 | 0.4182 / 30.1 / 17.1 | 0.3991 / 37.7 / 20.9 | 0.311-0.349 / 33.4-43.5 |
| Prev/chr21 | 12 | 0.4653 / 23.9 / 18.3 | 0.4648 / 23.9 / 17.1 | 0.3927 / 44.7 / 26.0 | 0.374-0.381 / 20.2-36.3 |
| Prev/chr21 | 24 | 0.5170 / 22.2 / 26.1 | 0.5127 / 22.8 / 17.2 | 0.4271 / 38.2 / 39.3 | 0.396-0.501 / 21.7-30.4 |

Wall times are means over three seeds (spread within a deterministic method is
timing noise only). Densities are the single repeated value, one decimal.

`dominating-set` reports status `partial` in all 18 cells and `clique` in 12 of
18: the first because coverage is below 0.95 (`dominating_set_adapter`), the
second because coverage is below 0.5. These are labels on the panel, not
failures; every cell delivered the requested size.

Peak resident set size of an `optimize` process: 1,410-1,574 MB across the 72
cells (maximum 1,574 MB), measured with `/usr/bin/time -l`. It did not differ
by method or size in a way worth reading beyond that range.

## Does `dominating-set` hold its advantage over `hybrid`?

In these six (pair, size) combinations, mostly yes, and the size of the claim
is small:

- **Cost.** `dominating-set` was faster in all six, 16.4-17.2 s against
  17.9-49.7 s for `hybrid` (the largest gap at wMel n=24, where `hybrid` took
  49.7 s and returned the identical panel). Its time is nearly constant across
  sizes; `hybrid`'s is not. Part of every figure is fixed pool loading.
- **Specificity.** `dominating-set` density was higher in three cells (wMel n=6
  and n=12, Prevotella n=24: +7.1, +6.7, +0.6) and equal to one decimal in the
  other three. It was not lower in any.
- **Coverage.** `dominating-set` coverage was lower than `hybrid`'s in four
  cells, by 0.0016, 0.0109, 0.0005 and 0.0043 (largest 0.011 at wMel n=12), and
  equal in two. In two cells (wMel n=24, Prevotella n=6) the two methods
  delivered the identical primer set.
- The audit's single instance (wMel n=12) was reproduced. It has the largest
  coverage difference in the grid and the second largest density gain.

`network` and `clique` did not match `hybrid` on coverage in any cell
(`network` 0.019-0.171 lower, `clique` lower in its best seed in every cell).
`network` gives a higher density than `hybrid` in five of six cells at that
lower coverage, so it trades coverage for density and is not dominated on
density alone. `clique` varies with the seed (coverage range up to 0.105 in one
cell), so a single `clique` run, as in the audit, is one draw from a spread.

## Limits of the claim

The gate cell was run from a revision of the script about four minutes older than
the committed one. This does not weaken the gate: the grid's own wMel n=12
`hybrid` rows, run under the committed script, reproduce the same figure.

Two pairs, one k (12), one reaction (phi29, 30 C), one pool size per pair, the
symmetric coverage window, jellyfish counting, one machine. Three seeds
established determinism for three methods and a spread for `clique`; they do
not add independent replicates of the pairs, so the evidence for
`dominating-set` rests on six (pair, size) cells. Differences of the size seen
here (coverage 0.001-0.011) were not tested for any consequence on an
amplification. Panel limits (`max_host_coverage` etc.), `background-aware`,
`ensemble`, other polymerases and `max_dimer_dg` were not examined.

## Recommendation

The audit figure generalised in direction on these cells: `dominating-set` cost
less, was no less specific, and gave up at most 0.011 coverage. That supports a
separate plan that considers changing the default, measured on more pairs and
at least one other reaction first. This record changes nothing, and `hybrid`
remains the default.
