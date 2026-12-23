# Stage 2 and union coverage without per-call copies

Date: 2026-12-23. Base: `ffaf810` (main after #165). Counter: KMC 3.2.4 (newly
installed here; earlier records on this machine used jellyfish). One pair,
one panel size, one machine, three runs per arm.

## What was measured

wMel (1.27 Mb) against *Drosophila* (144 Mb), k=12, `num_primers` 12, `hybrid`,
`max_sets` 1 (the default since 2026-12-16), from a fresh `prepare-candidates`
in a scratch directory. Each run starts from a clean copy of that directory:
`scripts/benchmarking/time_default_optimize.py <prepared> <params> 3 <out>`.

## Where the default `optimize` spent its time

Under `cProfile` (43.5 s profiled, about 23 s unprofiled):

- `_network_refine` (Stage 2): 29.3 s. Of the 16.6 s in
  `nx.algebraic_connectivity`, 12.5 s was `_preprocess_graph` copying each
  candidate subgraph into a new graph and 2.1 s building its Laplacian; the
  eigenvalue solve was 1.3 s. `nx.connected_components` on the filtered view
  was another 2.9 s.
- `union_coverage`: 8.6 s over 412 calls. Each call marked a boolean array
  the length of the sequence and summed it; against the 144 Mb host that is a
  144 MB allocation and a 28 ms sum.
- `mismatch_counts.load_kmer_counts`: 9.7 s over 2 calls, materialising the
  whole host table as an 8.3 M-entry dict (Known Issue 3). Not changed here.

## The two changes

1. `coverage.union_coverage` counts covered bases from merged intervals. Each
   span is cut into the slices `mark_span` would assign (via `slice.indices`),
   so the count is the bitmap's count. Checked against the old implementation
   for exact float equality on 3,000 generated cases in the test suite and
   100,000 more with a separate seed, including wrapped, over-hanging and
   out-of-range spans: no difference.
2. `stage2_connectivity.InducedSubgraphSpectra` builds the network's adjacency
   once and slices it per candidate. The Laplacian is built as
   `nx.laplacian_matrix` builds it, in the order the subgraph view iterates,
   and solved by networkx's own `tracemin_lu` routine with the same
   `RandomState(0)`. Checked inside the real run: all 132 Stage-2 measurements
   equal networkx's to the last bit, connectivity and largest component both.

## Result

| | wall (s) | selection (s) | refinement (s) | refinement evaluations | stop | coverage at 3 kb |
|---|---|---|---|---|---|---|
| before | 23.8, 24.8, 25.0 | 11.4 | 10.4 | 656 to 674 | `time_limit` | 0.7334 |
| after | 13.1, 11.8, 11.9 | 6.3 to 6.6 | 3.4 to 3.6 | 10,000 | `evaluation_limit` | 0.7381 |

Peak RSS (`/usr/bin/time -l`, separate runs): 1.28 to 1.32 GB before, 1.01 to
1.11 GB after.

**The delivered panel changed, and not because any value changed.** The
selection stage is identical in all six runs. The swap refinement has two
bounds, `swap_max_evaluations` (10,000) and `swap_max_seconds` (10 s, no CLI
flag). Before, each evaluation cost about 15.6 ms, the clock stopped it after
656 to 674, and the count varied run to run; no improving swap was found in
that prefix. After, an evaluation costs about 0.35 ms, the search completes
its 10,000 evaluations, and it finds one swap (`CGGTAAATCTAA` for
`CCTTACGTGAAC`) that raises effective coverage 0.7283 to 0.7334 and measured
coverage at 3 kb 0.7334 to 0.7381. The three runs after agree exactly, because
the stop is now a count; the three before agreed on the panel only because no
swap was found within the clock.

`what_actually_bounds_the_search_2026-09-17.md` recorded that this loop stops
on the clock and named timing jitter under the deadline as an unmeasured
candidate for run-to-run differences. This measures it on one pair: the clock
decided how much of the search ran, so the delivered panel depended on how
fast the machine was. It still can, on a pool or a machine where 10,000
evaluations take longer than 10 s.

## What this does not establish

- One pair, one panel size, one machine. The speed-up is per evaluation and
  per Stage-2 candidate, so it should transfer, but the size of the panel
  change is specific to this pool.
- That the new panel is better in any sense beyond the coverage the swap
  search optimises. It is what the configured search returns when it is
  allowed to finish.
- The host-table load (Known Issue 3) is unchanged: about 4 s and most of the
  remaining 1 GB. A batched neighbour lookup gave identical counts on all
  68,857 neighbour k-mers of this pool at about 0.3 s per call against 3.9 s
  for the full load; that is the next change, measured separately.
