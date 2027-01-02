# A binding-site set is judged in both orientations

Measured 31 December 2026 (wMel against *Drosophila*) and 2 January 2027
(*Prevotella* against human chr21) on this machine (Apple silicon, 18 GB),
branch `fix/filter-3prime-orientation` against `main` at `8487732`. Audit finding B1
in [the 2026-12-29 audit](2026-12-29-chemistry-and-optimisation-audit.md).

## The defect

The k-mer counter stores each k-mer in canonical form, the lexicographically
smaller of the k-mer and its reverse complement. Both spellings bind the same
sites, one on each strand, with the same duplex Tm and the same GC. Their 3'
ends differ, and two of the sequence rules in `filter.filter_extra` read only
the 3' end: the GC clamp (one to three G/C in the last five bases) and the
rule against three G/C in the last three. Step 2 applied the rules to the
stored spelling only, so whether a set of binding sites survived depended on
an alphabetical tie-break. The audit measured this on random k-mers: about 19%
of sets failed only because of the stored orientation, and about 19% passed
only because of it. Delivered 3' ends inherited a lean towards A.

## The change

- `filter.deliverable_orientation(primer)` keeps the stored spelling when it
  passes `filter_extra`, otherwise returns the reverse complement when that
  passes, otherwise None. The stored spelling is preferred, so every candidate
  that passed before is delivered unchanged.
- `filter.apply_sequence_rules(rate_df)` replaces the step-2 mask with that
  rule. A kept row's `primer` becomes the chosen spelling; its counts were
  measured on the stored spelling and describe the same sites.
- `kmer_tables.counts_for` answers every spelling with its canonical count. It
  answered 0 for the unstored spelling, which no caller reached while every
  primer came from a table (`query_scan`'s docstring recorded that
  assumption). With reverse complements in `step2_df.csv`, that 0 would read
  as "binds nowhere" to the position scan's absent-primer check and as
  "absent" to the blacklist count. `query_scan` already canonicalised, so the
  two routes now agree on every spelling.

The position index needed nothing: the scan stores a primer and its reverse
complement as two keys, and `PositionCache` reads both. `mismatch_counts`, the
exclusion filter and the counts route of `evaluate-set` already looked up both
spellings.

## Tests

`tests/test_a_binding_site_set_is_judged_in_both_orientations.py`:

- three 10-mers, one per outcome (only the reverse complement passes, both
  pass, only the stored spelling passes), and one that fails both ways;
- the step-2 stage keeps a row's counts under the new spelling;
- a text table and a KMC database answer the unstored spelling with the
  canonical count;
- end to end on the plasmid example: `step2_df.csv` holds reverse-complement
  spellings, and each one has non-empty foreground positions.

Seven of these fail on `main` with KMC on PATH, six without it (the KMC test is
then skipped). The guard on the examples passes on both trees.

`tests/test_query_scan_agrees_with_counting.py` pinned the old disagreement
between the table and the scan on a non-canonical spelling. It now pins their
agreement, and the comparison over random windows no longer drops the
non-canonical ones. `tests/test_reference_panel_evaluation.py` wrote a table
keyed by the primers as given; it now writes the canonical spelling, as a
counted table does.

### The background-aggregate world

`tests/test_the_background_gate_reads_the_aggregate.py` compared the default
step-2 table against a hash recorded on 8e0ff18. B1 changes that table by
design. `baseline_subset.py` runs the test world twice:

| run | sequence stage | after `max_primer` (10,000) | reverse-complement rows | matches 8e0ff18 |
|---|---|---|---|---|
| rescue off (stored spelling only) | 9,636 | 9,636 | 0 | yes, byte for byte |
| rescue on (this change) | 11,852 | 10,000 | 1,588 | no |

With the rescue off, this tree reproduces the recorded table and funnel
exactly, so the change to `counts_for` moved nothing there. The test now
compares the 8e0ff18 figures against a fourth run with the rescue off, and the
default against the figures above. The `max_primer` cap of 10,000 binds on
both the `sum` and `worst-case` runs now (the schema's maximum is 10,000, so
it cannot be raised), so the worst-case test compares the funnel before the
cut.

## Measurement: wMel against *Drosophila*

12-mers, phi29 at 30 C, Mg 10 mM, `max_primer` 2,000, `hybrid`, `max_sets` 1
(`params.json` here, with paths replaced). Both arms start from the same
counted tables; `filter` and `prepare-candidates` run with each tree, and
`optimize` with each tree at 6, 12 and 24 primers. Each delivered set 0 is
evaluated with the branch's `evaluate-set`. Every refinement stopped on
`evaluation_limit` after 10,000 evaluations. The `main` arm reproduces the O1
record's post-fix figures exactly (0.6520 / 75, 0.7347 / 147, 0.7951 / 241),
which checks the setup.

### Step 2

| | main | branch |
|---|---|---|
| k-mers loaded | 874,596 | 874,596 |
| after background gate | 706,756 | 706,756 |
| after sequence rules | 491,836 | 544,244 (+10.7%) |
| after Gini | 20,670 | 22,924 |
| shortlist | 2,000 | 2,000 |
| reverse-complement spellings in shortlist | 0 | 176 |
| 3' base A / C / G / T | 0.563 / 0.225 / 0.127 / 0.086 | 0.515 / 0.223 / 0.135 / 0.128 |
| `filter` wall time, peak RSS | 66.9 s, 2.78 GB | 74.9 s, 2.97 GB |

The shortlists share 1,824 of 2,000 binding-site sets (Jaccard 0.84). The 176
that entered have a median of 6 target sites and 9 host sites; the 176 they
displaced had 5 and 13. On step 2's own figures the shortlist is slightly
better. The filter costs about 12% more time, because a candidate that fails
in the stored spelling is evaluated a second time. A re-run of `filter` on the
branch took 75.8 s with a 2.78 GB peak.

### Delivered panels

| n | arm | fg_coverage | host sites | selectivity ratio | max gap (bp) | gap Gini | host sites/Mb | reverse-complement primers | Jaccard |
|---|---|---|---|---|---|---|---|---|---|
| 6 | main | 0.6520 | 75 | 6.03 | 66,194 | 0.752 | 0.522 | 0/6 | |
| 6 | branch | 0.6523 | 96 | 4.66 | 65,860 | 0.749 | 0.668 | 1/6 | 0.50 |
| 12 | main | 0.7347 | 147 | 3.51 | 28,171 | 0.724 | 1.023 | 0/12 | |
| 12 | branch | 0.7342 | 154 | 3.45 | 35,024 | 0.730 | 1.071 | 0/12 | 0.85 |
| 24 | main | 0.7951 | 241 | 2.94 | 21,704 | 0.759 | 1.677 | 0/24 | |
| 24 | branch | 0.7886 | 282 | 2.65 | 28,171 | 0.776 | 1.962 | 0/24 | 0.66 |

Wall time of `optimize` is unchanged (8.1-13.0 s on both).

## Measurement: *Prevotella* against human chr21

The same settings with the GC window moved to the target (genome GC 0.41,
window 0.26-0.56; `params_prevotella.json` here). The tables were counted
fresh from `tests/validation/genomes/prevotella.fna` and `human_chr21.fna`
with jellyfish. Every refinement stopped on `evaluation_limit` after 10,000
evaluations. The first branch run at 24 primers was made while the machine
was swapping: it took 506 s and its refinement stopped on the 10 s clock after
7,091 evaluations. A re-run once memory had recovered stopped on
`evaluation_limit` in 25 s and delivered the same 24 primers, so the clock did
not decide that panel; the table gives the re-run.

### Step 2

| | main | branch |
|---|---|---|
| k-mers loaded | 2,027,086 | 2,027,086 |
| after background gate | 1,807,538 | 1,807,538 |
| after sequence rules | 1,120,362 | 1,222,053 (+9.1%) |
| after Gini | 94,221 | 99,986 |
| shortlist | 2,000 | 2,000 |
| reverse-complement spellings in shortlist | 0 | 223 |
| 3' base A / C / G / T | 0.508 / 0.228 / 0.182 / 0.082 | 0.453 / 0.211 / 0.191 / 0.145 |
| `filter` user CPU time, peak RSS | 114.0 s, 2.51 GB | 133.5 s, 2.80 GB |

Wall time is not given for this pair: the branch arm ran at 51% CPU under
memory pressure from other programs (317 s against 152 s). User CPU time rises
by 17%.

The shortlists share 1,777 of 2,000 binding-site sets (Jaccard 0.80). The 223
that entered and the 223 they displaced do not differ on step 2's counts
(median 3 target sites and 0 host sites for both; mean host sites 0.4 against
0.5). Chromosome 21 is 47 Mb, so most candidates have no host site in it.

### Delivered panels

| n | arm | fg_coverage | host sites | selectivity ratio | max gap (bp) | gap Gini | host sites/Mb | reverse-complement primers | Jaccard |
|---|---|---|---|---|---|---|---|---|---|
| 6 | main | 0.4230 | 4 | 104.0 | 101,225 | 0.661 | 0.028 | 0/6 | |
| 6 | branch | 0.4230 | 4 | 104.0 | 101,225 | 0.661 | 0.028 | 0/6 | 1.00 |
| 12 | main | 0.4653 | 11 | 49.18 | 117,174 | 0.702 | 0.077 | 0/12 | |
| 12 | branch | 0.4700 | 7 | 66.14 | 117,174 | 0.648 | 0.049 | 1/12 | 0.50 |
| 24 | main | 0.5194 | 18 | 32.94 | 44,298 | 0.676 | 0.125 | 0/24 | |
| 24 | branch | 0.5298 | 11 | 46.64 | 43,457 | 0.616 | 0.077 | 1/24 | 0.60 |

The main panels used one candidate the branch displaced at n=12 and three at
n=24; each branch panel carries one candidate that is new to the shortlist.
Host counts on chromosome 21 are small, so a difference of a few sites is
within what a different search path produces.

## Reading

- The change is a correctness repair. A binding-site set's survival no longer
  depends on which spelling sorts first, and the 3'-base composition of the
  shortlist moves away from the counter's tie-break (T at the 3' end rises
  from 8.6% to 12.8%).
- The two pairs disagree on the delivered panels. On wMel against
  *Drosophila* the branch panels have similar target coverage and more host
  sites at all three sizes (+28%, +5% and +17%), with a larger worst gap at 12
  and 24 primers. On *Prevotella* against chromosome 21 the panel at 6 primers
  is identical, and at 12 and 24 primers the branch panels have slightly
  higher target coverage and fewer host sites (7 against 11, 11 against 18),
  on small host counts. Two pairs with opposite signs show no general effect
  on panel quality in either direction.
- On both pairs at most one delivered primer is a reverse complement. The
  panels change mainly through the `max_primer` cut: rescued candidates rank
  above others on step 2's ranking and take their places (176 on wMel, 223 on
  *Prevotella*), and the main panels used one to three of the displaced
  candidates. The search then took a different path. The order of the shared
  candidates in `step3_df.csv` is unchanged.
- The difference between "better on step 2's figures" and "more host sites in
  the delivered panel" is a property of the cut and the search, not of the
  rescued oligos. It is the same sensitivity the O1 record found: the panel
  moves when its inputs move, and the sign of the effect is not consistent.
- Panels recorded before this change were produced from a shortlist that
  depended on the counter's tie-break.

## Reproducing

```bash
export B1_WORK=/path/to/scratch PREPARED=/path/with/counted/12mer/tables
R=docs/validation/2026-12-31-a-binding-site-set-is-judged-in-both-orientations
git worktree add $B1_WORK/main_tree main          # the comparison tree
$R/prepare.sh main $B1_WORK/main_tree             # filter + prepare-candidates, ~70 s, ~2.8 GB
$R/prepare.sh fix "$PWD"
python $R/compare_shortlists.py                   # step-2 table above
$R/measure.sh main $B1_WORK/main_tree             # optimize + evaluate-set, n = 6, 12, 24
$R/measure.sh fix "$PWD"
python $R/table.py                                # delivered-panel table above
python $R/displaced.py                            # candidates that entered and left
python $R/baseline_subset.py                      # the background-aggregate world, rescue off and on
```

For the second pair, count the two genomes in `tests/validation/genomes/` into
a separate `PREPARED` under `params_prevotella.json`, use a fresh `B1_WORK`,
and set `TEMPLATE=$R/params_prevotella.json INPUTS=tests/validation/genomes`
(absolute paths) before `prepare.sh`; the other commands are unchanged.

`PREPARED` is a directory holding `wmel_12mer_all.txt` and
`drosophila_12mer_all.txt` with their provenance records, from `count-kmers`
on the two genomes in `examples/wolbachia_pool_design/input/`. The scripts
expect `python` to be the neoswga environment and `kmc` or `jellyfish` on
PATH.
