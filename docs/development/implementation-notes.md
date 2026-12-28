# Implementation notes: modules, artifacts, commands and parameters

> Moved from `CLAUDE.md` on 2026-10-01, verbatim apart from two corrections
> marked with that date, when that file was reduced to a
> working summary. Entries are dated records: a figure is what was
> measured on the date given, on the references named, and a later entry may
> correct an earlier one. `CLAUDE.md` keeps the short form and links here.

What each module, output file, command and params.json key does that its name
does not say, and why it is the way it is. For the generated key-by-key
listing see [params-reference.md](../params-reference.md); for the rules a
design run enforces see [design-contracts.md](design-contracts.md); for the
numbered defect record see [KNOWN_ISSUES.md](KNOWN_ISSUES.md).

## Architecture

### Entry Point

- `neoswga/cli_unified.py`: Main CLI entry point (all commands)
- Entry point defined in `pyproject.toml`: `neoswga = neoswga.cli_unified:main`

### Core Modules (`neoswga/core/`)

About 140 modules (143 files on 2026-10-01; the count of 75 recorded here
earlier was stale). `ls neoswga/core/` and the module docstrings are the current list;
what follows is only what the filenames do not tell you.

- **Optimizers** are dispatched through `unified_optimizer.py`:
  `hybrid_optimizer`, `dominating_set_adapter` + `dominating_set_optimizer`,
  `network_optimizer`, `background_aware_optimizer`, `clique_optimizer`. The
  `--minimize-primers` post-process is `optimization_service.reduce_result` via
  `run_panel_search(minimize=True)`, not a separate module (a dead
  `minimal_primer_selector` was removed 2026-10-26). The registered
  `background-aware` method is `BackgroundAwareBaseOptimizer`, which delegates
  to `HybridOptimizer`. The standalone three-stage `BackgroundAwareOptimizer`
  and its module-level `optimize()` / `compare_optimizers()` were deleted on
  2026-09-10: nothing dispatched to them, and its `_prune_background` had
  diverged from the one that ships.
- **`core/exceptions.py`** holds `StepValidationResult` and
  `StepPrerequisiteError`. `core/pipeline.py` re-exports both, so existing
  importers are unaffected and the re-exported objects are identical, which is
  what keeps `except` clauses matching. They moved because `cli_unified.py` and
  `cli/pipeline.py` imported `core/pipeline.py` at module scope only to make
  the exception catchable, and that import reaches scikit-learn through
  `rf_preprocessing`. Keep this module free of dependencies beyond `typing`
  and `dataclasses`.
- **`occupancy_coverage.py`**: occupancy-weighted coverage, accumulated over
  window edges rather than over bases. Extracted from `base_optimizer` on
  2026-09-17 when the rewrite pushed that module past its size budget;
  `BaseOptimizer._compute_effective_coverage` delegates to it and supplies the
  reach and geometry. The old loop made two full passes over the target per
  primer, so it cost the same on a 1.27 Mb genome whether a primer had two
  sites or two thousand. That was 95% of one objective evaluation while the
  144 Mb host everyone blamed was 16%. 19x to 21x faster, agreeing with an
  independent float64 oracle to 1e-12; the old float32 accumulation is why the
  delivered coverage moves by up to 2.4e-8. Neither this nor `_union_coverage`
  confines a window to the record holding its site, which is Phase 6's subject
  and is deliberately unchanged here. `coverage.merged_window_intervals` is the
  interval form of `_mark_window` and is tested against it base by base.
- **`selectivity.py`**: `selectivity_from_loads`, `selectivity_density_from_loads`
  and the `MAX_SELECTIVITY` / `SELECTIVITY_REFERENCE` constants. Extracted from
  `base_optimizer` on 2026-09-30, the same way and for the same reason as
  `occupancy_coverage.py`: one new configuration field pushed that module past
  its budget, and it had been sitting at exactly its required headroom, so any
  single line would have. All four names are re-exported from `base_optimizer`
  and are the same objects, which is what leaves two modules and six test files
  untouched; the underscored spellings are kept as aliases because that is what
  those importers ask for. The two functions belong together because the
  difference between them IS Known Issue 6.
- **`target_coverage.py`**: `TargetCoverage` and `coverage_by_target`, the loop
  that measures each foreground sequence's coverage fraction and the
  length-weighted aggregate over them. Extracted from `base_optimizer` on
  2026-10-02 the same way and for the same reason as the two above: adding the
  per-target figure to `compute_metrics` would have pushed that module past its
  budget. `_coverage_over_prefixes` returns `.aggregate` by the same arithmetic
  in the same order, so `fg_coverage` is unchanged. The reach curve moved to
  `coverage.coverage_curve` in the same commit to pay for the lines. It exists
  so a per-target floor can be enforced rather than only reported: see
  `min_per_target_coverage` below.

  The loop is called with TWO geometries and that is the point of the module.
  `_coverage_over_prefixes` supplies the unconfined fraction, which is
  `fg_coverage`; `confined_coverage_by_target` supplies the record-confined one
  through `coverage.confined_covered_bases`, which is what the per-target dict,
  `worst_target_coverage` and the floor use, and what `evaluate-set` reports.
  `compute_pool_metrics` calls both of the same two, so the full and the
  focused evaluator cannot disagree about either figure -- including about
  whether the confined one was computed at all, which `per_target_floor_in_force`
  decides for both. `not_computed`, `attach_per_target` and
  `DIRECTIONAL_UNAVAILABLE` are the three halves of that budget decision: the
  absent value, the one-off reporting pass, and the geometry the figure has no
  definition under. A target with no
  usable length is named in `unmeasured` and left out of `per_target`, and
  `.worst` is `None` whenever anything is unmeasured --
  `compute_per_prefix_coverage` writes 0.0 there, which is indistinguishable
  from a target a panel reaches nowhere in. It also
  holds `require_per_target`, which refuses a requested floor nothing measured,
  and `saturation_issues`, the warning for a target small enough that any panel
  covers it. Both moved out of `unified_optimizer` on the same day, which was
  over its ceiling with them in it.
- **`lazy_dimer.py`**: owns the one decision about how to screen dimers.
  `dimer_screen(pool, max_dimer_bp)` returns the dense `dimer_matrix` below
  `LAZY_DIMER_POOL_THRESHOLD` (4,000) candidates and the pairwise
  `LazyDimerCompatibility` above it, and all three searches ask it:
  `dominating_set_optimizer`, `network_optimizer` and `refine_hybrid_stage2`.
  The last two built the dense array unconditionally, and `plan-pool` sets
  `refinement_method="swap"`, so that was on the hot path -- at the 491,836
  candidates `all_qc` retains the array is about 242 GB, a MemoryError rather
  than a slowdown (audit finding F11). A threshold the dense form cannot
  represent, 8 or above in its 4**8 code space, also takes the pairwise branch
  rather than raising, so what was configured is always enforced;
  `tests/test_one_dimer_screen_for_every_pool_size.py` holds a shrinking
  allowlist of the sites that legitimately build a dense matrix.
- **`candidate_source.py`**: where a command's candidates come from, and in
  what order. (Corrected 2026-10-01: `open_source_or_list`, described next, was
  replaced on 2026-09-21 by `open_design_source`, which refuses a mismatched
  inventory instead of falling back; see
  [design-contracts.md](design-contracts.md#which-candidate-pool-a-command-searches).)
  `open_source_or_list` is the one rule all three commands ask:
  the inventory when the directory has one, the supplied list otherwise, with
  the frontier opening at the list's own size so no delivered panel moves.
  `plan-pool`, `optimize` and `expand-primers` each read `step3_df.csv` for
  themselves before Phase 4 (audit finding F1), which made everything the
  inventory retained beyond the `max_primer` shortlist unreachable.
  `order_candidates_by_background` lives here too, because ordering the scan is
  the same concern as choosing it.
  The frontier opens at the supplied list's size and only `plan-pool` reaches
  past it: `pool_planner` is the sole caller of `source.advance()`. That is
  deliberate as of 2026-09-19. Handing `optimize` the whole 20,670-candidate
  Wolbachia inventory instead of its 2,000-primer shortlist moves the delivered
  panel a long way (Jaccard 0.500/0.263/0.171 at n=6/12/24) and trades
  specificity for coverage: density falls 12-42% while coverage rises 1-6
  points. `max_primer` cuts on `bg_count / fg_count` ascending, so the
  candidates a refill reaches bind the host twice as often and the target half
  as often, and Stage 1's greedy has no specificity term to resist them (Known
  Issue 16). Do not give `optimize` an unconditional refill; make Stage 1
  specificity-aware first, or trigger a refill only on an unmet configured
  panel limit, the way a size row does
  ([measurement](../validation/frontier_refill_on_optimize_2026-09-19.md)).
- **`position_cache.py`**: in-memory binding-position cache, about 1000x faster
  than re-reading the HDF5 files. The constructor takes a fixed primer list;
  `load` and `release` move that window afterwards, which is what a frontier
  that advances needs. A released primer is remembered as released and
  `get_positions` raises for it, because an array that is gone reads exactly
  like one that never existed. `has_entry` answers whether the cache holds an
  ANSWER for a primer on a prefix, which is not the same question as whether
  that answer is non-zero; `require_entries` is the one rule both the inventory
  provider and a `--candidates` list check a batch against.
- **`reference_panel_evaluation.py`**: one record per reference genome, plus the
  target-against-host cross table and two reductions, for `evaluate-set`. Added
  2026-10-02 (Phase 2 of the genomic-diversity plan) because every figure the
  pipeline reports over several references is pooled: a primer frequent in one
  strain and absent from another passes the foreground gate like one present in
  both, and a host that is a small share of the summed background bases is
  invisible in `selectivity_ratio` (Known Issue 6, in a second place). Nothing
  here scores, constrains or defines a threshold, and no design stage reads it.
  Each quantity is a `panel_evaluation.Measurement`, so an unmeasured reference
  is `None` with a reason rather than a 0.0 that reads as a clean host, and
  `worst_target_coverage` / `worst_host_selectivity_density` are `None` whenever
  any member is unmeasured -- `host_profile.aggregate_loads` returning 0.0 for
  an empty list is the shape deliberately not copied. Sites come from one of two
  routes and the record says which: `positions` (the index, plus a scan where
  the caller allows it) also yields coverage and gaps, `counts`
  (`kmer_tables.counts_for`, falling back to `query_scan`) yields sites alone and
  reports the positional figures as unavailable WITH that reason. The two agree
  on the site count, verified on the prepared Wolbachia design: 10 candidates
  gave 50 Drosophila sites by the design's own index and 50 by a single pass over
  the 144 Mb FASTA with no table
  (`tests/test_a_host_by_path_agrees_with_the_designs_own_host.py`). A reference
  with length 0 -- an empty or unreadable FASTA -- is unmeasured rather than
  empty, because its length is the denominator of every figure.
- **`variant_table.py`**: the one door into a variant file, added 2026-10-02
  (Phase 4 of the genomic-diversity plan). `open_variants(path,
  reference_fasta)` reads a VCF or BCF through `pysam.VariantFile` -- imported
  lazily, the pattern `bam_coverage._require_pysam` sets -- or a TSV with a
  header of `chrom pos ref alt` and one optional 0/1 column per strain, and
  returns per strain two sorted int64 arrays giving each variant's
  `[start, end)` in CONCATENATED reference coordinates. `pysam.VariantFile`
  appears nowhere else in the package
  (`tests/test_variant_table_is_the_one_door.py`); a second raw open would get
  none of the refusals below. Contig name to record offset comes from
  `reference_layout.read_layout`, not a second mapping.
  Both formats are 1-based, which is stated because they could differ: VCF
  because the specification says so, the TSV reader by choice, so that one
  convention holds for both. Every refusal is a `ReferenceDataError`: a contig
  the FASTA does not hold, a REF allele that disagrees with the FASTA, an
  unsorted or interleaved table, a TSV genotype that is neither 0 nor 1, a TSV
  row with more or fewer columns than its header, a genotype naming an allele
  its row lacks, a breakend ALT, a symbolic ALT without `INFO/END`, a span past
  the end of its record, a file pysam cannot open (including a gzip rather
  than bgzip `.vcf.gz`, which pysam reports as `NotImplementedError` during
  iteration). The REF check is the one that earns its
  keep -- it catches a table made against another assembly AND a 0-based one,
  since a shift of one base disagrees with the sequence at nearly every row.
  Alleles are checked one record at a time against a streamed FASTA, so a
  host-sized reference is never held whole. A symbolic ALT with `INFO/END`
  spans `[POS - 1, END)`; pysam folds a declared END into `record.stop`, and an
  undeclared one is not read, so it is refused rather than read as one base.
  Genotypes are read from the record's own text, because pysam reports an
  allele index the row does not have as None, the same as an uncalled allele.
  The rule: any allele naming an ALT makes a carrier; otherwise any uncalled
  allele (`0/.`, `./0`, `.|0`, `./.`, no GT) makes the strain `unavailable`
  with that row as the reason; only a fully stated reference genotype is a
  non-carrier.
- **`variant_sites.py`**: which binding sites survive in which strain. Each
  site's k bases are looked up with `numpy.searchsorted` against the variant
  starts plus a running maximum of the ends, which is exact for intervals
  longer than one base. Site geometry follows the scanner (`string_search`):
  a circular reference is ONE ring of the concatenated sequence, so a site
  starting in the last k-1 bases continues at base 0, joining the last record
  to the first on a multi-record reference, and its bases are taken modulo
  that length. A position the run's geometry cannot produce (a wrap read as
  linear, an offset past the end) is `not_assessed`, never intact, and makes
  that strain's fraction, coverage and gaps unavailable. All counts are over
  the deduplicated union of the two strand keys, so a palindromic oligo's site
  is one site in the denominator as well as the numerator. A site is intact
  when no variant falls inside it and affected
  otherwise -- binary, and chosen because it needs no model: the shipped
  mismatch model is a uniform 4.0 C per mismatch with status `assumed` in
  `core/registry/model_evidence.json`. An affected site is never weighted,
  scored with `occupancy.mismatch_tm`, or called tolerated, and neither module
  imports an occupancy or mismatch model at all (asserted, not just intended).
  Affected sites are split by the distance of the nearest variant from the
  primer's 3' end at `THREE_PRIME_WINDOW_NT` (5 bases), measured on the strand
  the primer binds: a site is stored at the forward-strand offset of the k-mer
  for either strand, so the 3' terminus is at `pos + k - 1` on the forward
  strand and at `pos` on the reverse. The split is reported and nothing is
  compared against it. Per-strain coverage and gaps come from
  `coverage.compute_per_prefix_coverage` and
  `reference_panel_evaluation.gap_statistics` -- which was renamed from
  `_gap_statistics` for this -- over an `IntactPositions` view that answers as
  a `PositionCache` does with the intact sites only, so a strain carrying no
  variants reproduces the reference figures exactly rather than nearly
  (`tests/test_variant_sites_match_a_mutated_reference.py`). Reductions over
  the strains are `None` when any strain is unavailable.
  Three limits are carried in `LIMITS` and written into the output and the
  printed report, because a reader acting on an intact fraction needs all
  three: (1) a site GAINED in a strain through a variant is invisible, since
  sites are found on the reference and a k-mer a variant creates is never
  looked for; (2) an indel affects every site it overlaps and the coordinate
  shift it causes downstream is ignored, so positions in a carrying strain are
  reference positions and gap lengths there are approximate; (3) the table says
  nothing about sequence absent from the reference.
  The oracle test is what the module rests on: SNPs generated with a seed are
  written both as a VCF and as a mutated FASTA, and the intact-site set from
  the variant route must EQUAL the reference sites still found by scanning the
  mutated FASTA at the same coordinates -- over several seeds, and on a
  two-record reference with a SNP at the last base of one record and the first
  of the next. Equality, not a tendency.
- **`gpu_acceleration.py`**: CuPy-based thermodynamics helpers. Not reached by
  any pipeline stage, and `--use-gpu` says so rather than claiming otherwise.
  `batch_binding_probability` is vectorised; `batch_calculate_tm` loops in
  Python writing element-by-element into a CuPy array, which is slower than the
  NumPy path it replaces.
- **`advanced_features.py`** and **`gc_adaptive_strategy.py`** read as optional
  but are wired into the kept paths (`rf_preprocessing.py`, and `pipeline.py` /
  `multi_genome_pipeline.py` respectively).
- **`report/`** builds the quality reports. `report/metrics.py` reads
  `effective_conditions` from the run manifest in preference to params.json.
- Pre-trained scorer: `neoswga/core/models/random_forest_filter.skops` (skops
  format, with a SHA-256 allowlist in `models/checksums.json`).

### Data Flow

```
count-kmers            filter                 prepare-candidates     optimize
     |                    |                     |                       |
     v                    v                     v                       v
 *_Xmer_all.txt  -->  step2_df.csv +    -->  step3_df.csv      -->  step4_improved_df.csv
 (k-mer counts)       positions.h5           (ordered candidates)   (final primer sets)
```

**File outputs** (in `data_dir`):
- `step2_df.csv`: Filtered primers with fg_freq, bg_freq, gini, Tm
- `filter_stats.json`: Per-stage filtering funnel counts (rendered in reports).
  The stages are `total_kmers`, `after_fg_frequency`, `after_bg_frequency`,
  `after_thermodynamic`, `after_exclusion_blacklist` (written only when an
  exclusion genome or blacklist is configured), `after_gini`,
  `after_max_primer_cut` and `final_candidates`. The frequency row is split
  because the background gate is the `bg_bool` term, not the later stage that
  used to be labelled "After background/blacklist": that one sat between two
  configuration-gated blocks and was equal to `after_thermodynamic` on every
  run without a blacklist. `after_max_primer_cut` is usually the largest single
  reduction and used to have no stage name at all. On the bundled plasmid
  example the background gate removed 13,006 of 24,809 candidates and the
  `max_primer` cut removed 4,686 of the 5,186 that reached it. Directories
  written before 2026-09-10 carry the old `after_frequency` / `after_background`
  keys and still render.
- `step3_df.csv`: The candidate pool the optimizer reads, carrying the step-2
  measurements in a deterministic order. Step 2's own ranking leads that order
  (`step2_rank`, read off step2_df.csv's row order), with Gini demoted to a
  tie-break and the primer sequence last for totality. It no longer holds an
  amplification score -- see **The `prepare-candidates` stage** below.
- `step4_improved_df.csv`: Final optimized primer sets with enrichment scores
- `step4_improved_df_summary.json`: Authoritative optimizer metrics the report reads (coverage, effective_fg_coverage, selectivity_ratio, selectivity_density, fg_total_length/bg_total_length,
  effective_fg_sites/effective_bg_sites, selectivity_mode, ensemble_comparison, per_target_coverage, strand metrics). `metrics.strand_stats` holds all five strand figures per genome, foreground and host, keyed by prefix; `metrics.primer_occupancy` holds how much of the time each delivered primer is bound, empty when no conditions were attached; `panel_regime` holds which criterion limited the panel and which had no reference.
  Also `unindexed_candidates`: how many candidates the foreground position
  index could not place. Those cover nothing and so are invisible to
  selection; the pipeline path refuses rather than reporting a coverage
  figure that describes only the rest of the pool.
- `*_positions.h5`: HDF5 files with primer binding positions, one per prefix
  and k. Since 2026-09-25 they are written as **sorted blocks**: the k-mers
  sorted as bytes, an offsets array and every position concatenated, with
  entry i at `positions[offsets[i]:offsets[i+1]]`. The earlier layout used one
  HDF5 dataset per k-mer, and on the wMel index 376 MB of its 381 MB was HDF5
  bookkeeping. Sorted blocks bring that index to 24.7 MB and a full load
  from 37 s to 5.4 s, entry for entry identical
  ([measurement](../validation/position_index_layout_2026-09-25.md)).

  `core/position_index.py` reads both layouts and writes only the new one.
  An old index is converted on its next write and read in place until then.
  Keys stay as written, never canonicalised, because the reverse strand is
  read from the reverse complement's entry. An empty entry (scanned, occurs
  nowhere) and an absent one (never scanned) stay distinct: `get` returns an
  empty array for the first and None for the second.
  `index_format_version` stays 2, because it records whether the sites are
  join-safe and a layout change alters no site; `index_layout` names the
  layout. A write rewrites the whole file beside the old one and renames it
  into place, holding the old file open read-write so two runs sharing a
  directory still collide loudly (Known Issue 21). An older release reading
  a converted index refuses at step 4. A file an older `filter` wrote into is
  refused as `MixedLayoutError` and rebuilt by the scan.
- `*_{k}mer_all.provenance.json`: A sidecar recording the genome each k-mer
  table was counted from (absolute path, content fingerprint, digest
  algorithm, k). The fingerprint is a **full SHA-256** as of 2026-09-19. It
  used to hash the size plus the first and last 1 MB, so a substitution
  anywhere in the middle of a file over 2 MB left it unchanged and a
  same-length consensus or sample-specific assembly reused the previous
  genome's counts, index and inventory silently (audit finding F6). The stated
  reason was cost and measurement does not support it: SHA-256 runs at about
  2.5 GB/s, so hg38 is about a second, cached per input per run rather than
  recomputed once per k.

  `digest_algorithm` is what makes the upgrade safe. A record written under
  the partial hash carries a value that cannot be compared with a full digest,
  so it is UNKNOWN rather than stale: step 1 recounts it once, and step 2
  SKIPS it rather than refusing. Those two must stay distinct. Making
  `_table_is_current` false for such a record without teaching
  `_tables_counted_from_another_genome` the difference made every existing
  data directory fail step 2 with "counted from a different genome", which is
  alarming and untrue; 28 tests caught it. After the one recount the records
  are comparable and the guard is stricter than it has ever been. `count-kmers`
  writes it and reuses a table only when it matches; `filter` checks the same
  record before it starts. Without it, repointing `fg_genomes` at a new assembly
  and skipping `count-kmers` built the design from the previous organism's
  counts. Tables written before the sidecar existed have none, which is treated
  as unknown rather than stale: `count-kmers` recounts them once.
- `run_manifest.json`: One appended entry per step (version, git SHA, seed, input
  checksums, CLI invocation). `resolved_params` is a copy of params.json;
  `effective_conditions` is the reaction the step actually ran under, which is
  not the same thing — `retune_for_polymerase` and the GC-adaptive strategy set
  the polymerase, temperature and additives at run time and never write back to
  the file. `export` and `report` read `effective_conditions` in preference to
  params.json, which is what makes their Tm agree with the optimizer's.

## CLI Commands

Setup, reporting, simulation, multi-genome, coverage-gap and primer-expansion
commands are documented in the `neoswga-cli` skill
(`.claude/skills/neoswga-cli/SKILL.md`), which loads on demand.

### Standard Pipeline
```bash
neoswga count-kmers -j params.json  # Step 1: Generate k-mer counts
neoswga filter -j params.json       # Step 2: Filter candidate primers
neoswga prepare-candidates -j params.json        # Step 3: Prepare the candidate pool
neoswga optimize -j params.json     # Step 4: Find optimal primer sets
```

`optimize` can refuse with a step-4 prerequisite error rather than produce a
set. It does so when `step3_df.csv` is missing or empty, when the position
files are absent, and when the position index covers only part of the
candidate pool. The last case used to return a plausible result: the
unindexed candidates cover nothing, so selection never picks one and the
coverage reported is correct for the smaller panel actually delivered. The
remediation is to re-run `neoswga filter`. A caller that passes its own
candidate list programmatically is not subject to these checks.

`design --preset` (2026-12-21) applies the preset at step 2, as `filter
--preset` does, and steps 3 and 4 of the same run use the reaction it set:
`pipeline._initialize()` loads params.json once per process, so the globals
step 2 wrote are the ones the later steps read, and the run manifest records
the preset's reaction for all three. A `design` run that does not include step
2 (`--start-from 3` or `4`, or `--stop-at 1`) refuses a preset before any step
runs, because the pool was or will be filtered under params.json. Separate
invocations are different: a plain `optimize` after `filter --preset` resolves
its reaction from params.json. On the plasmid example with `low_temp` it
refused, because the candidate inventory held no candidate eligible under that
reaction. The same day `filter --ssb` was given the `None` default: as
`store_true` its absent value was False, which beat every preset that sets SSB,
so `filter --preset low_temp` ran with SSB off.
`tests/test_design_preset_reaches_every_step.py`.

### Quality Assurance (`--enable-qa`)

Accepted by every pipeline step; each one routes through
`core/pipeline_qa_integration.py`:

- `filter --enable-qa` runs `apply_post_step2_qa_filter` on step2_df.csv (3'
  stability, dimer-hub degree, integrated quality score), rewrites the CSV with
  a `qa_score` column, writes `qa_report.txt`, and corrects the last stage of
  `filter_stats.json`. A QA pass that rejects every candidate fails the step
  instead of writing an empty pool.
- `prepare-candidates --enable-qa` re-orders step3_df.csv by a `composite_score`. With the
  amplification model retired there is no RF half to blend, so this is the QA
  score alone; pass `--amp-model` to get the 0.7 RF / 0.3 QA blend back. The QA
  scores come from step2_df.csv when `filter --enable-qa` produced them, and
  are computed on the spot otherwise.
- `optimize --enable-qa` drops dimer-hub primers from the candidate pool before
  optimizing. The pre-filter is pairwise, so it costs O(n^2) dimer
  calculations.
- `count-kmers --enable-qa` has no QA hook (there are no candidates yet); the
  step logs that and proceeds.

The flag is per-invocation: it is assigned to `parameter.enable_qa` on every
step, so it cannot carry over to a later step in the same process.

### Failure records and step order

`design_failure.json` names the step that failed (`count-kmers`, `filter`,
`prepare-candidates`, `optimize`; `design` names the step it was running).
Since 2026-11-23 every nonzero exit of a design step writes one, not only a
`DesignError` reaching the boundary (`cli/_failure.run_pipeline_command`).
`prepare-candidates` and `optimize` refuse while a record from an earlier step
is present and leave it in place; a step's success clears only a record naming
that step, `count-kmers` also clears one naming `design` (written before
records named steps) or one that cannot be read, and `optimize` clears any. A
`design` refused before any step ran writes none. `optimize` also refuses a `step3_df.csv`
that the run manifest shows was prepared from a different `step2_df.csv`
(`run_manifest.step3_matches_step2`). `interpret` and `report` take
`export_is_blocked`'s verdict: `interpret` says "Not ready for synthesis" and
`report` keeps its grade and says "DO NOT ORDER". The record directory for a
design step is params.json's `data_dir` resolved against the working
directory, as `get_params` resolves it; `--data-dir` is ignored by the steps
and by the record.
`docs/validation/2026-11-23-tier1-bug-sweep.md`.

### The `prepare-candidates` stage

**Renamed from `score` on 2026-09-21, with no alias.** The old name described
work the stage stopped doing on 2026-09-05, and an alias would have left it
reachable and in every example someone copies. `neoswga score` now fails, but
NOT with a message naming the new command: argparse rejects it as an invalid
choice and prints all 39 subcommands, among which `prepare-candidates` has no
special standing. This entry claimed otherwise until 2026-09-24. Nothing was
left reachable, which was the point of removing it, but a user whose script
breaks is not told what to use instead -- and the repository's own Nightly E2E
workflow was one of those scripts, running red for three nights on this exact
line. `tests/test_workflows_invoke_real_commands.py` is the check that would
have caught it the day the rename landed. `--fast-score` went with it: it selected the
behaviour that had been the default since the model left the default path, so it
was a published flag that did nothing.

The stage prepares the candidate pool; it does not score it. The bundled random
forest was retired from the default path on 2026-09-05 (audit finding F0).

It was computing a prediction for every candidate and then discarding it. The
`min_amp_pred` gate removed 7 of 1222 candidates on the S. aureus panel and none
at all on E. coli (0 of 449) or M. tuberculosis (0 of 319), because the scores
cluster well above the default threshold of 10.0. And every step-4 consumer
reads only the primer column -- `unified_optimizer.py`, `dominating_set_optimizer.py`,
`background_aware_optimizer.py` and `primer_expansion.py` all call
`step3_df["primer"].tolist()`. Asked whether the score identified good primers,
taking the top half of a pool by it and optimizing over that produced the worst
of five half-pools, behind all three random halves.

The model is also fit to synthetic data generated by a hand-written rule in
`scripts/retrain_rf_model.py`, so it reproduces an opinion rather than measured
amplification, and under the default `fast_score` the delta-G features are zeroed,
making the prediction a pure function of the primer sequence -- blind to the
genome and to the reaction.

What the stage still does: it writes `step3_df.csv`, a required intermediate that
six modules read, carrying the step-2 measurements and the deterministic order
`order_step3_rows` establishes. That order is what makes an unseeded run
reproducible, and it does reach the optimizer, which is order-sensitive.

Retiring it changed no delivered panel: re-running the E. coli design returned an
identical 160-primer set. It costs 0.2 s instead of 3.1 s on 449 candidates and
writes 5 columns instead of 61.

**`--amp-model` restores the old behaviour**, score column and gate included.
`min_amp_pred` without it warns rather than silently doing nothing.

A model that cannot be loaded or fails its integrity check fails the step with
`ModelEvaluationError` and leaves `design_failure.json`. Until 2026-12-23 it was
replaced by a heuristic score (Tm, GC and 3' base rules on the same 0-20 scale)
with a warning that advised retraining, so the `min_amp_pred` gate ran on a
different quantity under the model's name. The heuristic is removed. The same
rule now holds in `predict-efficiency`, whose five components (model score,
network, coverage, dimer risk, simulation) each returned a constant on failure
(0.5, or 0.1 for dimer risk) and still produced a SYNTHESIZE / CAUTION /
DO_NOT_SYNTHESIZE recommendation; a failed component now fails the command, and
`--run-simulation` without a target genome is refused instead of skipped
(`tests/test_a_failed_score_is_not_substituted.py`).

The Python-only enhanced path (`predict_new_primers_enhanced`, for a model
trained on laboratory data with `scripts/train_enhanced_rf.py`) follows the
same rule since 2026-12-23. An absent or unloadable enhanced model raised
nothing: it returned None and the call answered with the bundled
synthetic-trained score, and a feature the model was trained on but the
feature engineer did not produce was set to 0.0. All three now raise
`ModelEvaluationError`. `predict_new_primers` also no longer calls
`warnings.filterwarnings("ignore")`, which silenced every warning for the rest
of the process; with it removed, a prediction under scikit-learn 1.10 emits
none (`tests/test_enhanced_prediction_does_not_substitute.py`).

### Optimization Methods
```bash
neoswga optimize -j params.json --optimization-method=hybrid           # default
neoswga optimize -j params.json --optimization-method=dominating-set   # fast graph-based
neoswga optimize -j params.json --optimization-method=background-aware # clinical, host-aware
neoswga optimize -j params.json --optimization-method=network          # Tm-weighted, dimer-screened
neoswga optimize -j params.json --optimization-method=clique           # guaranteed dimer-free set
neoswga optimize -j params.json --optimization-method=ensemble         # run all, keep best
neoswga optimize -j params.json --optimization-method=ensemble --ensemble-combine=union  # re-optimize over pooled primers
```

**Optimization Method Comparison**:

| Method | Speed | Best For | Notes |
|--------|-------|----------|-------|
| `hybrid` | Medium | General use (default) | Combines network + set-cover approaches |
| `dominating-set` | Fast | Large primer pools | Graph-based set cover, ln(n) approximation |
| `background-aware` | Slow | Clinical applications | Three-stage. Adds a host-binding term to Stage 1.5 pruning and to the Stage 2 refinement that chooses the panel. Measured against hg38 on the three GC-tier designs at n=24 and n=36, host sites in the delivered panel fall 7-35% against `hybrid` and coverage falls 0.1-3.1 points. At n=12 on those pools it returns the same panel as `hybrid`: Stage 1 yields only 18-19 primers there, so almost every one carries coverage nothing else supplies and the coverage term decides every removal by itself |
| `clique` | Slow | Sets that must be dimer-free | Max-clique on the compatibility graph (swga 1.0's approach). The only method that GUARANTEES no dimerising pair; the others penalise dimers but can accept one. Pools of ~200 candidates; not in the default ensemble |
| `network` | Medium | Tm-weighted selection | Tm weighted, dimer-screened; stops short rather than relaxing the constraint. The `dimer_penalty` multiplier defaults to 0.0 and only ever downweighted; as of 2026-09-10 this method carries the same hard guard as `dominating-set`, and unlike that one it stops rather than admitting an unscreened primer when the pool is exhausted |
| `ensemble` | Slow | Best-of, unsure which | Runs several methods on one shared cache, keeps the best by application-weighted `normalized_score`, prints a per-method comparison table |

**Ensemble** runs a configurable set of methods (default all four) and keeps
the winner. It builds the `PositionCache` once and re-seeds before each method,
so each method's RUN is reproducible and independent of the order the methods
were listed in. Pick the subset with
`--ensemble-methods hybrid network background-aware`. Selection is by
`normalized_score` (a [0,1] value comparable across optimizers; raw `score` is
NOT comparable), weighted by `--application`, then by the smaller set, then by
method name. Those tie-breaks matter: ties are common, because
`background-aware` wraps the same `HybridOptimizer` that `hybrid` uses and the
two frequently return the identical set. Selection used to be a bare `max()`
over a dict built in `--ensemble-methods` order, so a tie was decided by flag
order while this section claimed order-independence -- reordering the same three
tied methods returned three different winners. The runner-up table is written to
`step4_improved_df_summary.json` as `ensemble_comparison`.
`--ensemble-combine union` additionally re-optimizes over the pooled primers
from all methods (can beat any single method; guarded to never worsen).

**Cost of a default `hybrid` run, and what bounds its refinement.** Since
2026-12-23 Stage 2 reads each removal's connectivity and largest component
from one adjacency matrix (`stage2_connectivity.InducedSubgraphSpectra`), and
`union_coverage` counts merged intervals instead of marking a sequence-length
array. Both return the same values as before, checked exactly. On wMel against
*Drosophila* at n=12 the step went from 24 s to 12 s. The swap refinement is
bounded by 10,000 evaluations and by a 10 s clock (`swap_max_seconds`, no CLI
flag); it used to stop on the clock after about 670 evaluations and now
finishes the count in about 3.5 s, which on that pair finds one swap the clock
had cut off (coverage at 3 kb 0.7334 to 0.7381). Where 10,000 evaluations still
take longer than 10 s, the delivered panel depends on machine speed
(`docs/validation/2026-12-23-stage2-and-coverage-without-copies.md`). Since
2026-12-24 such a stop is a warning naming `swap_max_seconds`. 14 of 45 recorded
diversity-baseline runs stopped this way, the two-host D3 runs after 251-532
evaluations. Re-measured on today's code, D3 reaches all 10,000 in 3.8 s with
the clock at 10 s or lifted, and the two outputs are identical, so both bounds
are left as they are (`docs/validation/2026-12-24-a-clock-stopped-refinement-says-so.md`).
Since 2026-12-24 the occupancy site loads no longer load each background
table whole on first use. `optimize` fetches the counts its pool needs in one
batched `counts_for` per (prefix, k), on the opening pool and on every widened
frontier (`mismatch_counts.prefetch_pool_counts`). On the same pair that took
Stage-1 selection from about 6.6 s to 2.0 s and the step to about 8 s, with
peak RSS 0.43 GB instead of 1.2-1.4 GB and a byte-identical result
(`docs/validation/2026-12-24-background-counts-fetched-for-the-pool.md`).
`plan-pool` reaches the same fetch through `run_panel_search`. Since
2026-12-28 the commands that weigh one known set fetch it too:
`condition_sweep.sweep_conditions` once before its grid,
`cli.evaluate._occupancy_selectivity`, `PanelSources.weighted_load`, and
`set_improvement._Evaluator.fetch_counts`, which `improve_set` calls once with
the set and every screened candidate so that no later `full` evaluation makes a
second pass over a table. `evaluate-set` went from about 4.7 s and 1.2 GB to
1.8 s and 0.3 GB with byte-identical output; the filter's occupancy ranking
still loads whole tables
(`docs/validation/2026-12-28-an-evaluated-set-fetches-only-its-counts.md`).

**Coverage reach (important):** optimizers SELECT for coverage at the realistic
per-primer reach (`coverage.polymerase_extension_reach('realistic')`, ~3 kb for
phi29) — the same reach the result is scored on — while amplification-network
CONNECTIVITY uses single-molecule processivity (~70 kb). Hybrid/background-aware
thread the realistic `coverage_reach` into Stage-1 set-cover so selection and
the reported `fg_coverage` agree (and ensemble comparisons are fair).

A hybrid run prints **two** coverage figures and they do not match, by
construction. `HybridOptimizer._calculate_coverage` works in bins and is used
for progress reporting and the background-pruning floor; `fg_coverage` is
computed base-by-base and is the authoritative number in
`step4_improved_df_summary.json`. Both are labelled in the output —
`(estimated, binned)` against `(measured)` — so read the measured one.

### Choosing the set size

`num_primers` is the most consequential choice in a design and three tools bear
on it. They answer different questions and two of them stop at 20 primers.

- **`--auto-size`** estimates how many primers reach the `--application`
  profile's target coverage under the configured chemistry. It inverts a
  closed-form saturation curve over genome length, primer length, processivity
  and additive effects. It never reads the candidate pool, never looks at
  background binding, and is clamped to the profile's typical range, at most 20
  primers. It does not weigh specificity, so do not read its answer as the best
  size, only as the size that reaches a coverage target.
- **`--show-frontier`** is the trade-off tool. It builds a coverage against
  fg/bg ratio frontier over the real candidate pool using the binding
  positions, and reports where the application profile lands on it. It
  evaluates 4 to 20 primers, so it cannot describe a 96- or 160-oligo panel.
- **The marginal coverage table** that `optimize` prints needs no flag and has
  no size limit. It measures cumulative foreground coverage as the delivered
  primers are added in order, at the same reach the run was scored on, and
  reports the gain per primer in percentage points:

  ```
      n   coverage   pp/primer
     32      0.627        1.10
     96      0.890        0.41
    160      0.943        0.083
  ```

  A flat `pp/primer` column means more primers buy little coverage. It is
  measured on one delivered set in its delivered order, so each row is a lower
  bound on re-optimizing at that size, and it says nothing about specificity.

The two flags work on `optimize` and on `design`. On the measured sweeps
coverage rises monotonically while selectivity density peaks near n=32 for
*M. tuberculosis* and is already falling by n=32 for *E. coli*, so the coverage
curve alone will not tell you where to stop.

```bash
neoswga optimize -j params.json --auto-size --application clinical
neoswga optimize -j params.json --show-frontier
neoswga design -j params.json --auto-size
```

### Utility Commands
```bash
neoswga plan-pool -j params.json --design-grid grid.json  # design per condition
neoswga validate --quick            # Validate installation
neoswga validate --smoke -j params.json  # Check a config: schema, unknown keys,
                                    # genome files, then all four steps against a
                                    # packaged 6 kb target under your chemistry
neoswga build-filter --genome genome.fna -o ./  # Bloom filter for a large background
neoswga show-presets                # Show reaction condition presets
```

### `evaluate-set` against several references

```bash
neoswga evaluate-set --from-results results/ --set 0 --genome target.fna \
    --background host1.fna host2.fna [--scan-background] -o eval/
```

Three additions of 2026-10-02, all after the fact: no design code changed.

- `--background FASTA...` takes hosts by path. Before it, the background came
  only from `parameter.bg_prefixes` / `bg_genomes`, so no command could score a
  delivered set against a host that was not in the design. The bookkeeping is
  `cli/_common.background_references_from_genomes`, a sibling of
  `bootstrap_params_from_genome` that deliberately does NOT write to the
  `parameter` module: a host supplied for evaluation is not a host the design
  used, and the pooled fields read those globals. Prefix and genome travel
  together to `kmer_tables.counts_for`, which is that function's stated
  requirement.
- `--from-results DIR` with `--set N` reads one delivered set through
  `delivered_set.read_delivered_set`, the reader `export`, `interpret`, `report`
  and `simulate` use. It refuses to be combined with `--primers`.
- `evaluation.json` gains `per_target`, `per_host`, `target_host_pairs`,
  `worst_target_coverage`, `worst_host_selectivity_density` and
  `per_reference_notes`. Every field it carried keeps its name and its
  arithmetic: with no `--background` the pooled figures are computed by the code
  that always computed them, which
  `tests/cli/test_evaluate_set.py::test_the_new_blocks_do_not_change_a_run_without_them`
  pins. With hosts given by path and none configured, the pooled host fields have
  a measurement where they previously had None, and they are withheld (None)
  whenever any of those hosts could not be measured.

Cost: a counted host needs no table and no memory beyond the scan;
`--scan-background` locates the sites instead, which measures host coverage and
holds the reference in memory (332 MB on a 144 Mb reference, 2.3 GB on hg38 --
`docs/validation/query_scan_2026-09-25.md`). Counting is the default for that
reason, and a counted host's coverage is unavailable with that reason rather than
zero.

`rescore-set` lost its hand-rolled copy of the per-prefix coverage loop at the
same time (`cli/iterate.py`): it caught a bare `Exception` per primer and
reported 0.0, which is the silent-zero defect, and it ignored record starts and
the circular flag. It now calls `coverage.compute_per_prefix_coverage` and emits
the same field names.

`design --multi-genome` now refuses. It called
`multi_genome_pipeline.design_pan_genome_primers`, which has never existed in
this package; run on 2026-10-02 it logged "Multi-genome mode enabled for 2
genomes" and then printed an `AttributeError` traceback and exited 1. The refusal
names the supported route (`fg_genomes` in params.json, one `fg_prefixes` entry
each). `design --min-coverage` went with it: it fed the same absent entry point
and nothing else on that path read it.

### `evaluate-set --variants`: a SNP table as the statement of diversity

```bash
neoswga evaluate-set --primers SEQ1 SEQ2 --genome reference.fna \
    --variants strains.vcf -o eval/
```

Added 2026-10-02 (Phase 4 of the genomic-diversity plan). Diversity can be
stated as one FASTA per strain, which the per-reference blocks above already
evaluate, or as variants against one reference, which is what a canonical-SNP
matrix or a VCF from a mapping pipeline holds. This is the second form. It is
an evaluation flag only: no schema key, no default, and no selection stage
reads it. A params.json key, if one is ever wanted, belongs to Phase 6.

- The reading is `core/variant_table.py` plus `core/variant_sites.py`, both
  described under Architecture, including the three limits of the route and the
  oracle test the model rests on.
- `evaluation.json` gains `per_strain` (per strain: intact sites, affected
  sites split 3'-proximal / distal with the window stated, coverage and the
  three gap figures over the intact sites only, and the per-primer intact
  fractions) and `variant_route` (the table's provenance, the reference
  figures, the two reductions, and `limits`). Each entry of the existing
  `primers` list gains `intact_fraction_every_strain` -- the lowest intact
  fraction for that primer over the strains -- and
  `intact_fraction_by_strain`. Without the flag nothing is added and no
  existing field moves.
- A fraction is `None` rather than 0.0 for a primer with no site on the
  reference, and for any primer in a run where some strain is unavailable. Zero
  of zero sites intact is not zero percent intact, and a 0.0 there reads as a
  primer whose sites the variants destroyed.
- One reference per run. A variant table is stated against one assembly. With
  one foreground genome that is the reference; with more than one CONFIGURED,
  readable or not, the run is refused unless `--variants-reference FASTA`
  names one of them. Counting configured rather than readable genomes is
  deliberate: picking the only readable one placed a table silently, and the
  REF check cannot always tell near-identical strains apart. The refusal's
  advice was tested by following it
  (`tests/cli/test_evaluate_set_variants.py::test_two_configured_genomes_are_refused_and_the_advice_works`):
  the first version told a `-j` user to pass `--genome`, which with `-j`
  replaces `fg_genomes`, leaves two prefixes and one FASTA, and was refused
  again with the same advice. That case now says to leave `--genome` off. The
  chosen reference is logged, printed above the per-strain rows, and recorded
  as `variant_route.reference_fasta`.
- When positions come from a position index, `reference_layout.verify_layout`
  checks its stored record starts against the FASTA the table is placed on,
  and the configured length against the FASTA's; either disagreement is
  refused. When this run scanned the FASTA itself the index has no record
  starts and that half of the check is recorded as not run, which is correct:
  those positions come from the same file.
- Review of 2026-10-02 found and closed, each with a test and a mutation that
  fails it: a palindromic oligo counted twice in the denominator (a strain with
  no variants reported 2 of 3 sites intact); a VCF half-call `0/.` read as the
  reference allele; a symbolic `<DEL>` read as its one padding base; a gzip
  (not bgzip) `.vcf.gz` escaping as `NotImplementedError`; wrap-around sites on
  a circular reference tested in flat coordinates, so a SNP in the wrapped part
  was missed; a TSV row longer than its header accepted; a genotype naming an
  allele its row lacks misreported as missing; and the running maximum in the
  mask, which no test exercised. `tests/variant_invariants.py` asserts
  `intact + affected + not_assessed == reference_sites` on every block a test
  builds.
- `evaluate-set` joined `cli/_failure.REPORT_ONLY_COMMANDS` with this flag. It
  reads a params.json to find the reference and now raises `ReferenceDataError`
  for a variant table it refuses, which says nothing about the design whose
  directory `-j` named; without the entry it would leave `design_failure.json`
  beside a finished design and `export` would refuse a panel no run had failed
  on. `improve-set` was on that list for the same reason.
- `run_evaluate_set` was at 199 source lines against a 200-line budget, so the
  background block moved to `_background_totals` and the new logic went into
  `_variant_blocks`, `_variant_reference` and `_attach_per_primer_intact`. No
  ratchet entry was added or raised.

### `mismatch_model`: a position-dependent mismatch model, off by default

```json
{"mismatch_model": "position-dependent"}
```

Three values: `uniform` (the default and the shipped behaviour),
`position-dependent`, `position-dependent-3prime`. params.json only; there is
deliberately no CLI flag, so the key is the one documented route and
`tests/test_params_json_routes_optional_keys.py::TestMismatchModel` is the one
place its reachability is pinned.

**Why two new modules rather than a patch.** `mismatch_counts.
mismatch_class_counts` enumerates every neighbour, looks each one's count up,
and then collapses the result to one total per Hamming distance. Position and
identity are gone before any thermodynamics runs, so no penalty applied
downstream can depend on them. `core/mismatch_sites.py` keeps the neighbour
instead; the enumeration and the count lookups are the same ones, so the
counting cost does not change.

**Two terms, switched separately, because their evidence differs.**

- *Duplex stability* (`position-dependent`). `core/mismatch_model.py` walks the
  duplex through `thermodynamics.DELTA_G_MISMATCH` and converts the free-energy
  difference to a melting-temperature shift by the first-order perturbation of
  `Tm = dH/(dS + R ln C)`, which replaces `- distance * penalty` and nothing
  else. Position enters through the flanking stacks, not a position index.
  Registry record `mismatch_duplex_delta_g`, status `estimated`: the table is a
  measurement taken at 37 C in 1 M Na+, and applying it near 30 C in magnesium
  buffer on 8-12mers is not.
- *3'-terminal extension* (`position-dependent-3prime`). A separate multiplier
  on a site whose 3'-terminal base is mismatched. Registry record
  `three_prime_mismatch_extension`, status `assumed`, and the record says what
  would settle it. It is a separate value of the key so a later measurement can
  overturn it without touching the duplex term.

**The table's domain is INTERNAL positions, and that cost a defect.**
`DELTA_G_MISMATCH` is an internal single-mismatch set. The first version
applied it at the first and last base too, where a position has one flanking
stack rather than two and dangling-end / terminal-mismatch parameters
(Bommarito et al. 2000, which this repository does not carry) are the
applicable set; it also dropped that end's `NN_INIT_CORRECTIONS` term because
the terminus was no longer Watson-Crick paired. Dropping a positive correction
is stabilising, so the two could net out positive -- a mismatch making the
duplex look MORE stable than the perfect match -- and the clamp at zero then
substituted exactly zero penalty, the most favourable value available.
Measured over 1,400 random primers at three polymerases: **771 of 8,400
terminal neighbours (9.2%) would have been clamped, and 0 of 43,199 interior
ones.** A host 12-mer differing from a primer only at a terminal base would
have been weighted as well as an exact host match, where the shipped model
charges it 4 C. It also moved the validation figures: the model's apparent
held-out advantage was entirely this.

So a neighbour with a mismatch at either terminus does not use the table at
all; it takes `- distance * mismatch_penalty`, the uniform number, exactly as a
tandem-mismatch doublet already did. The 3'-terminal extension factor of the
`-3prime` variant still applies on top, because that is an extension effect and
not a duplex one. The clamp stays as a guard, and
`test_the_clamp_never_binds_at_an_internal_position` is what makes "it never
binds" measured rather than hoped. This is the "unknown is not zero, and not
success" rule: an unmeasurable quantity must not get a default that happens to
be the best available value.

With terminal positions on the uniform penalty, the duplex term charges a
3'-terminal mismatch *less* than most interior ones (4.0 C against 10-19 C on a
12-mer). That is not a claim about extension; it is why the 3'-terminal rule
has to be a separate term rather than something the duplex term expresses, and
`test_the_duplex_term_alone_does_not_single_out_the_three_prime_base` pins it.

**Its own duplex walk, and why that is not a duplicate.**
`compute_free_energy_for_two_strings` abandons the walk once the running total
passes `penalty * 10`, which is right for the dimer screen it was written for
and truncates a whole-duplex sum. It also applies no nearest-neighbour rotation
symmetry, so `DELTA_G_MISMATCH` -- which holds only the 64 doublets with a
Watson-Crick 5' position -- misses the doublet on the 3' side of every mismatch
and charges it the flat 4.0 kcal/mol. The new walk fixes both and that function
is unchanged for its one existing caller (`rf_preprocessing`, the retired RF
feature path). A doublet with two mismatches is in neither orientation, because
the source does not parameterise tandem mismatches, and takes the penalty; at
the default depth of one mismatch that case does not arise.

A mismatch shift is clamped at `<= 0`. At a terminal position the arithmetic
can net out positive, because a mismatched end also loses that end's initiation
correction, and letting that through would raise a mismatched site's occupancy
above its perfect-match value -- a mismatch turning a rejection into a pass.

**Where the key reaches, and where it deliberately does not.** The dispatch is
inside `occupancy.weighted_site_load`, not at each call site, so every consumer
of that number arrives through it: `optimize` and `plan-pool` (through
`base_optimizer._effective_site_load`), `evaluate-set`, `improve-set` (through
`reference_panel_evaluation`), the condition sweep, and the filter's candidate
ranking in `pipeline._rank_by_occupancy`. `base_optimizer` resolves it once at
construction beside `mismatch_penalty`, for the reason that argument exists.
`host_profile.expected_site_load` -- the modelled background used when there is
no host genome -- has no k-mer neighbours to weight, so
`_modelled_site_load` requests `UNIFORM` explicitly rather than inheriting the
configured model; a position-dependent foreground over a uniform modelled
background would be a ratio between two different models, and
`test_the_modelled_background_path_asks_for_the_uniform_model` pins it at the
source.

**A non-uniform load is never reported as the uniform one, and no consumer
reports one with no mode at all.** `PrimerSetMetrics.selectivity_mode` gains
`occupancy-position-dependent` and `occupancy-position-dependent-3prime` beside
`exact`, `occupancy` and `modelled`. `panel_evaluation` hardcoded
`mismatch_penalty: "assumed (uniform in identity and position)"` on every
assessment, including one computed under another model; `_mismatch_evidence`
now reads the mode and emits the record for the model that actually ran.

The dispatch made the key reach six consumers in one change, and only the
optimizer recorded which model it had used -- so five commands printed a
weighted load from an extrapolated table with nothing saying so, while the
schema text asserted the opposite. Each now carries it, always, and the value
is `"occupancy"` under the shipped model so no existing figure moves. The
fields added:

| command | output | field added |
|---|---|---|
| `optimize`, `plan-pool` | `step4_improved_df_summary.json` | `selectivity_mode` already existed; its value set widened |
| `evaluate-set` | its result JSON | `occupancy_selectivity_mode` |
| `evaluate-set`, `analyze-set`, `report-pool`, `improve-set` | each per-reference record | `weighted_site_load_mode`, and the `basis` string gains the model and the extrapolation distance under a non-uniform model only |
| the condition sweep | each `ConditionPoint` | `selectivity_mode` |
| `filter` | `filter_stats.json`, and the ranking log line | `occupancy_ranking_mode` |
| `report` | the specificity narrative | reads `selectivity_mode` and names the model when it is not uniform |
| every step | `run_manifest.json` `effective_conditions` | `mismatch_model` |

`improve-set`'s memoised load cache also takes the model into its key. It is
constant within a run today, which is exactly what made it safe to leave out
and one process-wide change away from answering with the other model's number.

**It is part of the request's identity.** `DesignRequest` gains
`mismatch_model`, so `request_hash` moves with it; two designs that deliver
different panels recorded one hash before. The RESOLVED value is stored, so an
absent key and an explicit `uniform` compare equal -- they deliver identical
designs, and the hash is a design's identity. That follows
`candidate_retention` rather than `optimization_method`, which keeps `None`
because a CLI flag has to beat the file; there is no flag here.
`resolve_design_request` refuses an unrecognised value before any search.
Recording it in `effective_conditions` also earns drift detection: `filter`
under one model and `optimize` under another now warns, through the same path
that already caught a preset applied on one step and not the next.

**The extrapolation's size is stated wherever the model runs.** No threshold
refuses a design for being far from the table's 37 C reference, because no
threshold has a reference and the registry's rule is that a range is enforced
where one is recorded and invented nowhere. So the distance is reported:
`mismatch_model.extrapolation_notice` gives the degrees and the buffer
mismatch, `log_extrapolation_once` warns once per (model, temperature) from
inside the one dispatch, and the notice is carried in the assessment's evidence
and in `effective_conditions`. A Bst design at 63 C is 26 C out of domain and
used to say nothing.

**One canonical form is one site group.** Two neighbours that are each other's
reverse complement share a canonical form, which happens for near-palindromic
primers; `NeighbourSite` carries both `readings` and the count once, and the
scoring function takes the more stable reading. Summing `count` over the groups
therefore cannot double count. Groups are deduplicated within a distance class,
exactly as `mismatch_class_counts` deduplicates, which is what makes the
reduction to the uniform load exact at any depth.

**Measurement.** `docs/validation/2026-10-02-position-dependent-mismatch.md`
and `scripts/benchmarking/mismatch_model_ranking.py`. On the twenty-one
scorable published panels no benefit is demonstrated: within study the model is
below the uniform one (mean area under the curve 0.39 against 0.43) and held
out by study it is above it (0.57 against 0.48) but below the 0.62 majority
baseline, and the largest gap is about two panels. The script writes counted
tables outside the repository and refuses a `--table-dir` inside it, because a
run has to leave `git status --porcelain` unchanged. Distance 2 costs about 19x
distance 1 and stays behind `max_mismatches`.

### `background_aggregate`: what "the background" is, in steps 2 and 4

```bash
{"background_aggregate": "worst-case"}
```

Added 2026-10-02 (Phase 7a of the diversity and multi-host plan). One key for
what a design means by "the background" when it lists several hosts:

- `sum`: every listed host present at once. `filter` divides a summed count by
  the summed background length and `base_optimizer` sums site loads across
  background prefixes, which is what the pipeline has always done, so this is
  the default and no existing design moves.
- `worst-case`: the hosts are alternatives, one of them not known in advance,
  so each is judged on its own length and the panel's figure is the worst
  host's.

**Why the choice exists.** The pooled gate is decided by length share.
Measured on the reference against three hosts (3.3 Mb, 144 Mb and 3.30 Gb),
hg38 is 95.7 percent of the pooled length, so the pooled ceiling is within 5
percent of hg38's own while the numerator still charges a candidate for its
sites on the two small hosts. Pooling reached 73.6 to 92.4 percent of the
hg38-only design's occupancy-weighted density on hg38, and the smallest host
became the worst one. `docs/validation/2026-10-02-diversity-baseline.md`, Q4
and Q5. This is Known Issue 6 -- a figure that moves with background size -- in
a new form.

**`worst-case` is not the default**, and the reason is the project's own rule
that a default follows a measurement. Which reading is right for a panel of
several hosts is the open question the Phase 7 measurement was written to
answer, and it has not been answered. `mean` is not offered at all:
`host_profile.aggregate_loads` accepts it because that function serves a panel
of modelled profiles, but an average over hosts is neither every host at once
nor the worst one.

**What 7a wired.** The key, PLUMBED and VALIDATED, changing no figure.

| Place | What it holds |
|---|---|
| `neoswga/core/schema/params.schema.json` | the two values, the `sum` default, and the text saying `worst-case` is unmeasured as a default |
| `core/parameter.py` | the module global, `None` when absent, assigned in `_apply_params_only_keys` |
| `core/background_aggregate.py` | `SUM`, `WORST_CASE`, `BACKGROUND_AGGREGATES` and `resolve_background_aggregate` -- the one definition and the one resolver |
| `core/design_request.py` | `DesignRequest.background_aggregate`, the RESOLVED value, so it enters `_HASHED_FIELDS` and `request_hash` |
| `cli/_common.py` | `effective_conditions`, so the run manifest names the reading, and a change between steps is condition drift |
| `docs/params-reference.md` | regenerated by `scripts/render_schema.py` |

**What 7b made act: the step-2 background gate.** `core/background_gate.py` is
new and holds the arithmetic; `filter.get_all_rates` resolves the key and
dispatches on it. The vocabulary stays in `core/background_aggregate.py`, and
the two are apart because 7c's step-4 figures share the vocabulary and not the
arithmetic, and because `filter.py` and `pipeline.py` are both near their size
budgets.

| Place | What 7b changed |
|---|---|
| `core/background_gate.py` | `pooled_verdict` (today's rule, transcribed), `worst_case_verdict`, `host_panel` (the prefix-to-own-length pairing), `pool_counts`, `per_host_columns`, `host_column_names` |
| `core/filter.py` | `rates_by_prefix` returns the per-(prefix, k) counts keyed by prefix; `get_rates_for_one_species` is now that plus `pool_counts`; `get_all_rates` takes `bg_seq_lengths` and `background_aggregate` and records the applied value on `df.attrs` |
| `core/pipeline.py` | `step2` passes each host's own length and hands the applied value to `_write_filter_stats` |
| `core/report/metrics.py` | `FilteringStats.background_aggregate`, and the loader's field whitelist is now DERIVED from the dataclass |

Under `worst-case` a candidate passes only when its frequency on EACH host's
own length is below the scaled `max_bg_freq`. Under `sum` the gate is the
pooled rule unchanged: one summed count over one summed length.

**The per-host counts cost no extra lookup.** The per-(prefix, k) results were
already separate before the merge loop in `get_rates_for_one_species`; 7b
returns them keyed by prefix as well, and the pooled function is now the
per-prefix one followed by `pool_counts`, so the two cannot disagree about a
count. A count lookup has a fixed cost per call, which is why nothing is
recounted.

**An absent per-host count BLOCKS under `worst-case`.** This is a deliberate
difference from `sum`, where an absent pooled count passes, on the argument
that a k-mer missing from a counter's table may still have sites the string
search finds and the later stages filter again. That argument does not carry to
a worst case: the worst of a set one of whose members was never measured is not
a measured worst, and passing it would report a specificity the panel has not
been shown to have. `sum` keeps the old rule exactly.

Three configurations refuse rather than guess, all under `worst-case` only:
prefixes and lengths that cannot be paired one to one (`bg_seq_lengths` is
derived per `bg_genomes`, and the genome-library path can append a prefix
without a length); a host with no positive length; and a Bloom filter
background, which answers for the pooled background and for which `parameter`
deliberately leaves `bg_prefixes` empty, so there is no per-host count to
reduce over.

**`step2_df.csv` gains one `bg_count_<host>` column per host**, named from the
prefix's basename, in the configured order, with a position appended if two
basenames collide. They are written only when there are two or more hosts: with
one host the column would repeat `bg_count` value for value, and withholding it
keeps every single-host table byte-identical, which is what makes `worst-case`
with one host the same design as `sum` with one host rather than merely the
same verdicts. `_candidate_carry_columns` carries a fixed list, so step 3 is
unchanged. The ranking keys are unchanged and still end on the primer
sequence, so the counter's emission order cannot change a result.

**`filter_stats.json` records `background_aggregate`**, read off the frame the
gate returned rather than resolved a second time. The report reads it:
`FilteringStats` is built from that file, so a key it does not declare is a
TypeError in `report`, and the loader's hand-maintained whitelist had left
`occupancy_ranking_mode` declared, written and silently dropped. The whitelist
is now derived from the dataclass fields. `after_qa`, which
`pipeline_qa_integration` adds, is still filtered out by design and the funnel
does not render it.

**Measured on a synthetic two-host world** (14 kb target; 40 kb and 2.0 Mb
hosts; k = 10, where the `4**(10-k)` scaling is 1; `max_bg_freq` 5e-6, so the
pooled ceiling is 10.2 sites and the small host's own is 0.2). With the key
absent and with `sum`, `step2_df.csv` reproduces the pre-change digest in every
column that existed before, row order included, and the funnel matches stage
for stage. Under `worst-case` the background gate removes 1,122 more candidates
(13,708 against 12,586 survivors) and all 26 surviving 10-mers of a stretch
planted three times in the small host, which the pooled gate admits on the
large host's length. Pinned in
`tests/test_the_background_gate_reads_the_aggregate.py`, whose `sum` baseline
is the figures recorded from 8e0ff18 rather than a second run of the new code.

**Not yet measured on real data.** The Phase 7 measurement is rerunning Phase
3's D3 under `worst-case` and reporting per-host density, target coverage and
panel size against `sum` and against the C2 controls:

```bash
python scripts/benchmarking/diversity_baseline.py \
    --host-scale-pass --host-scale-background <hg38> \
    --background-aggregate worst-case
```

That flag does not exist on the script yet; the designs it builds take the key
through their params.json. Until it is run, nothing here argues for changing
the default.

The resolved value is stored rather than the raw one, so an absent key and an
explicit `sum` compare equal: they deliver identical designs and the hash is a
design's identity. That follows `candidate_retention` and `mismatch_model`
rather than `optimization_method`, which keeps `None` because a CLI flag has to
beat the file. There is no flag for this key, deliberately, so there is no
precedence to preserve.

**The seam, for the phases that act.** There are two routes to the value and
one definition of it. Code holding a resolved request reads
`DesignRequest.background_aggregate`; code running inside a step, under the
`parameter` globals, calls `resolve_background_aggregate()` with no argument.
Nothing else reads the key, because a stage reaching into `parameter` itself
would carry its own fallback and the key would appear to work while one reader
disagreed (Known Issue 8, one layer down).

**What 7c made act: step 4's per-host figures.** `core/per_host_metrics.py` is
new and holds both the per-host measurement and every reduction over hosts. A
third module rather than a third copy of the rule: `base_optimizer.py` was at
its size budget, and the quantity is per host while every figure that module
produces is pooled.

| Place | What 7c changed |
|---|---|
| `core/per_host_metrics.py` | `HostFigures`, `BackgroundReading`, `measure_background`, `limit_figure`, `host_site_charge`, `AGGREGATE_REDUCED` |
| `core/base_optimizer.py` | `PrimerSetMetrics` gains `background_aggregate`, `per_host`, `worst_host` and the three `worst_host_*` reductions; `compute_metrics` makes one call; `__init__`'s argument takes `None` and resolves through the seam; `_modelled_site_load` loses its second default |
| `core/pool_metrics.py` | `PoolMetrics` records the same reading, so the search sees what acceptance will hold the panel to |
| `core/pool_objective.py` | `violations` and `shortfall` read through `limit_figure`. `_LIMITS` is unchanged |
| `core/panel_evaluation.py` | `PanelAssessment.per_host` beside `per_target`, plus `background_aggregate` and a `worst_host_selectivity_density` measurement |
| `core/hybrid_optimizer.py` | `_count_background_sites` reduces through `host_site_charge`; `background_aggregate` is a class attribute the two wrappers assign |
| `core/unified_optimizer.py` | resolves the key once per run and passes it to every optimizer it builds |
| `core/report/per_host_table.py`, `core/report/metrics.py` | the per-host table at two or more hosts, and the two fields that carry it |
| `core/panel_score.py` | the normalised score, extracted to make room in `base_optimizer.py` |

**The pooled figures keep their pooled meaning under both readings.** This is
the one design decision in 7c that the plan left open, and it went the other
way from the plan's wording. The plan said to put the worst host's value into
`selectivity_density`, `total_bg_sites` and `bg_coverage` and to re-report the
pooled figures under new names. Two things argued against it. Six call sites do
arithmetic on those fields without a None check -- `float(metrics.bg_coverage)`
in the ensemble table and in `step4_output`, `math.isfinite(selectivity_density)`
in `pool_planner`, and three more -- and the unmeasured-host case requires
`None`. And every output carrying one of them would have had to start naming
the aggregate, which is six chances to miss one; that is exactly how
`occupancy_ranking_mode` came to be written and discarded. So the pooled fields
are left alone, the reductions get explicit names
(`worst_host_selectivity_density`, `worst_host_background_sites`,
`worst_host_bg_coverage`), and `background_aggregate` is recorded beside both.
No key means the pool in one output and one host in another, which is the guard
this phase was given, satisfied more strictly than by renaming.

**The limits bind per host through one dispatch.** `limit_figure(metrics,
metric)` is the only place step 4 branches on the key. Under `sum`, and for
every limit that is not background-measured, it is the attribute lookup
`violations` and `shortfall` already performed. Under `worst-case` the three
background-measured rows read their reduction instead. `_LIMITS` is untouched,
so there is no new limit key and no per-host threshold list -- the Phase 7
guard. `AGGREGATE_REDUCED` is pinned to equal the set of `_LIMITS` rows marked
as needing a background, so a fourth such limit cannot be added and quietly
evaluated on the pool.

**Each limit reduces independently**: the lowest per-host density, the highest
per-host site count, the highest per-host coverage. The host with the worst
density need not be the one with the most sites, and under `worst-case` the
panel must clear every limit whichever host turns up. `worst_host` names the
density's host only; `per_host` is the whole table.

**No per-host ratio is offered.** `selectivity_ratio` carries no length, so
between hosts of different size it moves with the host rather than with the
panel (Known Issue 6). Each `per_host` row carries `comparable:
"selectivity_density"` and the report's table says the same in prose. The
pooled ratio is also what `normalized_score` reads, and it is not reduced over
hosts: doing so would change which method an ensemble run picks, which is a
decision rather than a repair.

**An unmeasured host makes the worst case unknown.** `position_cache.has_entry`
is the question asked, not a hit count (Known Issue 15): a host a primer was
scanned against and binds nowhere has an entry and a site count of zero, and
that zero is a result. A host with no entry has no result, and the zero
`get_positions` returns for it reads as perfect specificity. All three
reductions are then `None`, `pool_objective._unmet` fails the limit, and
`shortfall` is infinite. Under `sum` such a host is exactly as invisible as it
was, which is the same deliberate asymmetry 7b recorded for the step-2 gate.

**One host is one design.** With fewer than two hosts the pooled figures ARE
the per-host figures and are carried over rather than recomputed, so
`worst-case` and `sum` agree in every figure exactly. Recomputing would not:
`_coverage_over_prefixes` returns `(fraction * length) / length`, which is not
bit-identical to `fraction`. `host_site_charge` has the same property by
construction, since a density carried back onto the pooled length is the
pooled count when there is one host.

**The `background-aware` host term, and which stage decides.** Known Issue 14
is the reason the order matters. `_prune_background` (Stage 1.5) and
`_network_refine` (Stage 2) both charge the host through
`_count_background_sites`, and Stage 2's output is the delivered panel -- that
was established by instrumenting both stages on a two-host world and comparing
their recorded outputs against the result, not by reading the source, because
Stage 1 can return at or below `final_count` and skip both. Under `worst-case`
the charge is the worst host's site DENSITY carried back onto the pooled
length. Density, because counts are not comparable across hosts of different
size; back onto the pooled length, because `background_weight` scales this term
against a coverage term and was calibrated with counts on this side. On the
test world a candidate with 3 sites on a 30 kb host charges 3 pooled and 132
per host, while one with 30 sites on a 1.29 Mb host charges 30 pooled and 31
per host -- the two readings rank them in opposite orders, and the delivered
panel changes and scores better on the worst host.

**Withdrawn on 2026-11-07: that combination is now refused.** The ranking above
holds and the magnitude does not. The per-host charge equals the pooled one
multiplied by `sum(host lengths) / worst host length`: 44 on the test world, and
1029, 24 or 1.05 on this project's three-host panel depending on which host is
worst. `background_weight` (default 2.0) was chosen against pooled counts, so a
weight tuned under `sum` would buy up to a thousand times more host avoidance
under `worst-case`, paid for in coverage. No measurement establishes the weight
under the per-host reading, so `background-aware` with `worst-case` and two or
more hosts raises `InvalidDesignRequest`, at `run_optimization` before any
optimizer is built, at the constructor, and in `host_site_charge`. An ensemble
whose method list includes it, or which runs the default list, is refused the
same way. Every other method honours the key, the per-host figures are still
computed, and the limits still bind per host. With one host nothing is refused,
because the two readings are identical. What would settle it is recorded on
`per_host_metrics.refuse_uncalibrated_host_term`: Phase 3's D3 design rerun
under `worst-case` across a range of `background_weight`.
`tests/test_the_host_term_has_one_calibration.py`.

`stage2_background_weight`, the swap refinement's host-coverage axis (#146),
does not follow the key. It reads the POOLED `bg_coverage` under both readings,
so its weight keeps the calibration it was measured under and there is nothing
to refuse. Under `worst-case` that axis and the per-host limits therefore read
different figures, which is deliberate until a measurement says otherwise.

**Measured on 2026-11-08** (`docs/validation/2026-11-08-background-aggregate-measured.md`).
Phase 3's D3 design (wMel against *L. plantarum* and *Drosophila*) built under
both readings on the same code, with no panel limits configured. The per-host
step-2 gate removed 82,307 more candidates (11.6%), the shortlists after the
`max_primer` cut shared 1,812 of 2,000, and the delivered panels were identical
at 6 and 12 primers and differed by one primer at 24, moving each per-host and
per-strain figure by a few percent in both directions. Step 4's
`worst_host_selectivity_density` equalled the independent evaluator's weighted
density against the smallest host at every size. One design, one pair of hosts:
no benefit is demonstrated, so `sum` remains the default. The panel limits
under `worst-case` were not exercised, because none has a reference threshold.

**The modelled-profile path reads the key**, which is what 7a deferred.
`_modelled_site_load` had `getattr(self, "background_aggregate", "worst-case")`
shadowing a key whose default is `sum`; that second default is gone and the key
decides. Only a panel of SEVERAL profiles is affected -- `aggregate_loads` over
one profile is that profile under either reading -- and nothing in the CLI or
the schema supplies a panel, so no reachable design moves. `worst-case` over
such a panel is now reachable for the first time, which it was not when the
value was hardcoded.

`core/host_profile.py` was NOT added to `WATCHED` in
`tests/test_no_capability_is_unreachable.py`. Doing so needs three new
`KNOWN_UNREACHABLE` entries -- `fit_profile`, `fit_profile_from_fasta` and
`recommended_order`, none of which any command reaches -- and that list is
empty and documented as meant to stay so. The wiring buys nothing there either
way: `aggregate_loads` and `expected_site_load` are already reachable by that
walk's own definition, through `_modelled_site_load`. The reason is recorded
beside `WATCHED`.

**Cost.** Per-host figures are measured only when two or more hosts are
listed. Sites, sites per Mb and coverage come from the per-prefix positions
`compute_metrics` already holds. The occupancy-weighted load is the one
quantity positions cannot supply: under mode `exact` each host's load is its
own site count, free and exactly consistent with the pooled figure, and
otherwise one `occupancy.weighted_site_load` call per host is added. The pooled
call is deliberately NOT replaced by the sum of those, because `(a + b) * theta`
and `a * theta + b * theta` are not the same float and the pooled figures must
not move.

**Verified against the pre-change tree.** Every pooled step-4 figure on a
synthetic two-host world (40 kb target; 40 kb and 1.72 Mb hosts, the small one
carrying every oligo and the large one none) is byte-identical to what `63875a1`
printed, under the key absent, `sum` and `worst-case`, and for both the
two-host and the one-host panel. The constants are in
`tests/test_per_host_figures.py`. The pooled density there is 44.0 and the worst
host's is 1.0, so `min_selectivity_density: 10` passes pooled and fails per
host; pooled `bg_coverage` is 0.022 and the worst host's is 0.950, so
`max_host_coverage: 0.5` does the same.

**Still not measured on real data.** The Phase 7 measurement is unchanged and
still outstanding; the command is above. It needs hg38 in the host panel and
about 8 GiB for one `filter`, run one at a time, and
`scripts/benchmarking/diversity_baseline.py` still has no flag for this key --
the designs it builds take it through their params.json. Nothing in 7a, 7b or
7c argues for changing the default.

7b's step-2 half is asserted positively instead, in
`tests/test_the_background_gate_reads_the_aggregate.py`, in
`test_no_schema_key_is_inert.py` (which now names the consumer as well as the
two resolvers) and in
`test_design_options_have_effect.py::test_background_aggregate_changes_the_step2_gate`.
`tests/test_background_aggregate_is_plumbed.py` keeps the part of 7a's
non-effect claim that is still true, as
`test_the_two_readings_differ_only_in_this_field_of_the_request`: the resolved
request differs in nothing but the key, so any difference a stage produces
comes from the stage reading it.

7c's step-4 half is in `tests/test_per_host_figures.py` (the figures, the
limits, the unmeasured host, the one-host identity, the report and the saved
record) and `tests/test_the_host_term_reads_the_aggregate.py` (which stage
decides, the charge, and the delivered panel).
`test_design_options_have_effect.py::test_background_aggregate_moves_the_step4_figures`
replaced 7a's `..._moves_no_step4_figure_before_7c`. No non-effect claim about
this key survives.

### `improve-set`: from an existing set to proposed edits

```bash
neoswga improve-set -j params.json --primers SEQ1 SEQ2 \
    [--background host.fna ...] [--scan-background] [--max-edits 5] -o improvement/
neoswga improve-set --from-results results/ --set 0 --genome target.fna -o improvement/
```

Added 2026-10-02. The handler is `cli/iterate.run_improve_set` and the logic is
`core/set_improvement.py`. It reports and applies nothing: the only file it
writes is `improvement_report.json`, and no `step4_improved_df.csv` is written
or changed.

The four steps, and what each is built from:

1. **Evaluate.** `reference_panel_evaluation.evaluate_reference_panel`, on the
   `ReferenceSpec` list `cli/evaluate._reference_specs` builds, so the two
   commands agree on what a reference is. Oligos absent from the index are
   found by scanning, and mixed lengths need nothing special (Known Issue 20).
2. **Attribute, per oligo.** Sites on each target and host from the
   evaluation's `per_primer_sites`; marginal coverage per target as the
   evaluation of the set minus the evaluation of the set without the oligo;
   dimer partners in the set through `lazy_dimer.dimer_screen`; Tm from the
   resolved reaction against `min_tm`/`max_tm`. "Sole cover of some region" is
   a marginal coverage above zero, so it is unknown when the marginal is.
3. **Propose**, in four sections (`sections` in the report, in this order).
   `drop`: an oligo whose marginal coverage is exactly zero on every target.
   `add`: a candidate that raises the worst target's coverage. `swap`: a
   candidate that dimerises with exactly one oligo of the set, replacing that
   oligo. `trade_off_drop`: an oligo whose removal raises the worst
   target-against-host selectivity density; the entry carries the density
   before and after and the coverage change per target. No threshold is defined
   for any of these; each rule is a comparison of two measured figures.
4. **Check.** An add is screened against every oligo that stays, at the
   configured `max_dimer_bp` and `max_dimer_dg`, and against the Tm window, and
   its sites must be known on every reference, target and host; a candidate
   failing any of these is counted in `candidate_pool` and not listed. The
   configured panel limits are evaluated through
   `panel_acceptance.enforce_constraints` with no repair budget, against the
   references params.json names, and are advisory: a miss is named on the
   proposal. A set whose limits cannot be evaluated carries `evaluated: false`
   with the reason, not a pass.

Within a section the order is the gain in the worst target's coverage, then the
worst host site density (an unmeasured one sorts after every measured one at
the same gain), then the number of oligos changed. `--max-edits` bounds each
section separately, and each section reports `shown` and `considered`.

Four corrections made on 2026-10-02 after review, each with the case that
showed it:

- **Trade-off drops are not improvements.** The density rule is satisfied by
  the member of any set with the lowest target-to-host ratio. A set of six
  oligos with equal target sites and 5, 5, 5, 5, 5 and 6 host sites was told to
  drop the sixth "for high host load", and following the first-ranked entry
  repeatedly would empty a set. No threshold has a reference, so none was
  added: these entries moved to their own section, the label was removed, the
  wording states only what is measured, and the section carries
  `is_improvement: false` and `lowest_ratio_member_always_qualifies: true` as
  data. Every section carries `each_entry_evaluated_alone: true` and
  `jointly_applicable: false`: two oligos covering the same bases each have
  zero marginal coverage, and dropping both was not evaluated.
- **`--max-edits` is per section.** Applied to one ranked list, five helpful
  candidates filled the report and the oligo that binds nothing was never
  shown. `--max-edits 0` shows nothing and still says how many were considered.
- **A candidate with unknown host binding is not an option.** A candidate
  absent from a configured host index, with no scan, ranked first with an
  unmeasured host load. It is now counted in `candidate_pool.unmeasured`, with
  up to five examples naming the candidate, the reference and the reason. The
  same holds on a target. A host that cannot be measured at all therefore
  blocks every add, and the report says why.
- **A failure leaves no record.** `improve-set` resolves the design request to
  read `fixed_oligos`, so a refused params file reached the command boundary as
  a `DesignError`, which wrote `design_failure.json` into the design's
  `data_dir`; `export` then refused a finished design, and nothing cleared the
  record because clearing is a design step's job. `cli/_failure.py` now holds
  `REPORT_ONLY_COMMANDS`, and `write_failure_artifact` writes nothing for a
  command in it. The error is printed and the exit code is nonzero as before,
  and what the design commands record is unchanged.

The advisory limit check uses the evaluation's geometry: targets circular
unless `--linear`, not params.json's `fg_circular`. The limit evaluator has one
circular flag for every reference, where the evaluation gives hosts
`bg_circular`. When a configured host's geometry differs from the targets' and
the difference can change a figure (a host-coverage limit is set, or the
references are scanned), the limits are reported as not evaluated with that
reason. With the defaults (circular targets, linear host) this is the outcome
for `max_host_coverage` and for any limit under `--scan-background`.

With `max_dimer_dg` set and reaction conditions that carry no temperature,
`set_improvement` raises instead of screening at an assumed 37 C.

**The prediction is the evaluation.** `evaluate_reference_panel` gained a
`sources` argument (`PanelSources`), which is where one evaluation reads
positions, counts and weighted loads. `set_improvement.MemoisedSources` keeps
what was read, so the set, the set without each oligo and the set with each
candidate are all evaluated by the unchanged evaluation code while each
reference is read once. Its keys name the reference in full (prefix, genome
path and length for counts), a primer the held position cache lacks causes a
rebuild, and the weighted load is keyed on the reaction's fingerprint. It is
internal to the module. A proposal's predicted figures are that evaluation on
the edited set, and
`tests/test_improve_set_cli.py::test_the_predicted_figures_are_what_evaluate_set_then_reports`
compares them with `evaluate-set` run in a separate process. The agreement
shows the two commands share one model; it is not an independent check of the
model, and the report carries a note saying so.

**`evaluate-set` and `coverage_reach`.** Both commands resolve the reach
through `coverage.resolve_coverage_reach`. `evaluate-set -j` ignored the key
until 2026-10-02 (an inert key, Known Issue 8): with `coverage_reach: 800` it
reported 3000. It now honours the key when a params file is given and writes
`extension_reach_source` beside `extension_reach_bp`. No file it accepted is
newly refused: a value the reader rejects already fails the schema check in
`validate_params_json_file`, which was confirmed by running `evaluate-set -j`
with 0, -5, "x" and 2.5 before the change.
`tests/test_improve_set_cli.py::test_both_commands_measure_at_the_configured_coverage_reach`
pins the agreement with the key set.

What it does not do, deliberately or for now:

- It does not call an optimizer and proposes single edits only (one drop, one
  add, or one swap). Compound edits were not attempted.
- While any target is unmeasured it proposes nothing, because every ranking is
  by the worst target and that is then unknown. The attribution is still
  reported, and an oligo whose sites could not be established on a target is
  `unavailable` there with the reason.
- The candidate pool is `data_dir/step3_df.csv` through
  `candidate_source.open_design_source`, at the frontier that file names.
  Without `-j` there is no pool, and only the diagnosis and drops are produced
  under the default limits (`settings.source` in the report says which).
- `fixed_oligos` is read from the design request
  (`design_request.design_request_for_run`), where it already existed. It was
  accepted and hashed before this command and had no reader; this is its first.
  `excluded_oligos` is honoured the same way: such a candidate is not offered.
- Each evaluation of a candidate reads no reference again, but it does compute
  coverage on every target, so the cost grows with pool size times the number
  of targets. This has not been timed on a real pool here.
- A candidate's self-dimer is not rechecked here; only its pairing with the
  oligos that stay is.
- `improve-set` has no `--polymerase` flag and `evaluate-set` has one, so the
  two agree when that flag is not used to override the params file.
- Host aggregation other than per-host reporting (the plan's Phase 7
  `worst-case` mode) does not exist yet, so an add is not required to be clean
  against every host; its host binding must be KNOWN on every host, and host
  load then enters the ranking only.
- It has not been run on real data in this repository. The check planned for
  it is that the delivered Wolbachia set 0 is offered no edit that raises the
  worst target without costing density.

`--smoke` takes about 4 s against the packaged plasmid pair and exits non-zero
when the configuration would fail, so it is usable in CI. It resolves the genome
paths in params.json relative to the working directory, exactly as a real run
does: pointing it at `examples/plasmid_example/params.json` from the repository
root correctly reports both FASTAs as missing, because that file names them
relatively.

## Key Parameters (params.json)

**Primer filtering**:
- `min_k`, `max_k`: Primer length range (default: 6-12, use 12-18 for longer primers)
- `min_fg_freq`: Minimum foreground frequency (default: 1e-5)
- `max_bg_freq`: Maximum background frequency (default: 5e-6)
- `max_gini`: Maximum Gini index for binding evenness (default: 0.7,
  re-derived 2026-09-10 against delivered coverage). At 0.6 the gate removed
  primers the optimizer had selected: 8 of 160 delivered on E. coli, 1 of 200 on
  S. aureus, 5 of 36 on M. tuberculosis. The kept pools top out at 0.6877,
  0.6932 and 0.6985, and all three shipped configs already set 0.7. The Gini is
  NaN, and the primer is dropped, below `min_gini_sites` combined binding sites:
  one site gives no gap and two give a single gap, whose Gini is identically
  0.0, the best value available. Before that rule 86% of the shipped chr21 pool
  and 96.2% of the plasmid pool scored 0.0.
- `min_gini_sites`: Minimum recorded binding sites, across both strands, before
  the Gini index counts as a measurement (default: 3, the first count at which
  it can vary). Settable in params.json. The `--min-gini-sites` flag on
  `neoswga filter` is accepted and does nothing (see Known Issue 8); use the
  params.json key until that is wired. Lower
  it to 2 or 1 for a small target, where single-site primers are most of the
  pool: on the shipped plasmid example 10,158 of 10,532 indexed k-mers bind
  exactly once, so the default removes nearly all of them.
- `max_primer`: Primers to keep after filtering (default: 500). It bounds the
  working shortlist written to `step2_df.csv`, not what a design can ever reach
  -- see `candidate_retention`.
- `candidate_retention`: Which candidates a design may ever select, and which
  therefore get a background position index. `all_qc` (default) admits every
  candidate clearing the declared hard gates. `post_gini` also requires the
  evenness gate, as an ADMISSION rule rather than a ranking: a candidate that
  misses it is recorded with an explicit failed assessment naming the gate, and
  is not eligible. Both leave `max_primer` in charge of the shortlist, so the
  optimizer's runtime does not move with this setting.

  The eligible set and the indexed set are the same set in both modes, and a
  test pins that. They were not: `post_gini` indexed 20,670 candidates while
  marking all 491,836 eligible, so a design reaching one of the others would
  have scored it against an absent index and read perfect specificity. The
  mode is part of the admission-policy digest, so switching it opens a new
  generation rather than inheriting the other mode's verdicts.
  On the Wolbachia design the two index 491,836 and 20,670 candidates, costing
  443 MB and 18.9 MB
  ([benchmark](../validation/wolbachia_retention_benchmark_2026-09-16.md)).

  **Retention has not been shown to buy anything.** Measured 2026-09-17 once
  Phase 4 made the retained candidates reachable: at panel size 12 the
  shortlist (2,000), the post-Gini inventory (20,670) and all hard-QC
  candidates (491,836) all reach a selectivity density floor of 60 and all fail
  at 80, and the two larger universes deliver panels agreeing to sixteen
  significant figures on both density and coverage. The 471,166 candidates only
  `all_qc` holds changed nothing and cost 772 s against 41 s, plus 123 s of
  cache build and 785 MB of index against 20 MB. The larger universes also
  report a LOWER density on any row they cannot satisfy, which is the Stage 1
  drift recorded in `docs/validation/violation_magnitude_2026-09-17.md` rather
  than retention's doing, and the two cannot be separated until Stage 1 is
  constraint-aware. One pair, one panel size, so this is "no benefit
  demonstrated", not "no benefit exists"; the default is unchanged
  ([measurement](../validation/retention_changes_no_delivered_panel_2026-09-17.md)).

  The shortlist-only `legacy` mode was removed on 2026-09-16. It gave a
  background index to the 2,000 shortlisted candidates only, so the 489,836
  that cleared hard QC without being shortlisted -- 963,931 of their 979,672
  index entries carry real host sites -- scored against an empty background and
  read as perfectly specific. That is the silent-zero shape of Known Issues 5, 6
  and 13, reached by a fourth route. A config still naming it is refused with a
  message saying what replaced it and why.

**Thermodynamics**:
- `polymerase`: "phi29" (30C), "equiphi29" (42-45C), "bst" (60-65C), "klenow" (25-40C)
- `reaction_temp`: Reaction temperature in Celsius
- `na_conc`, `mg_conc`: Salt concentrations (mM)
- `dmso_percent`, `betaine_m`, `trehalose_m`: Common additive concentrations
- `ethanol_percent`, `urea_m`, `tmac_m`, `formamide_percent`: Advanced additives
- `min_tm`, `max_tm`: Melting temperature range

**Polymerase Presets**:

| Polymerase | Temp | Primer Length | Use Case |
|------------|------|---------------|----------|
| `phi29` | 30C | 6-12 bp | Standard SWGA, high processivity |
| `equiphi29` | 42-45C | 12-18 bp | Higher specificity, GC-rich targets |
| `bst` | 60-65C | 15-25 bp | LAMP-like applications, thermostable |
| `klenow` | 25-40C | 8-15 bp | Room temperature, lower processivity |

**Optimization**:
- `optimization_method`: read from params.json since 2026-09-05; it was inert
  before that, and Known Issue 8 records why. An explicit
  `--optimization-method` on the CLI still wins over the configured value, an
  absent flag does not. Values: 'hybrid' (default), 'dominating-set' (fast),
  'background-aware' (clinical), 'network'.
- `num_primers`, `target_set_size`: Requested primer set size (default: 6).
  **It is a request, not a guarantee** (decided 2026-09-14). The delivered panel
  is never larger, and may be smaller for two benign reasons before any pool
  deficiency: Stage 1 stops once the coverage target is met, and selection stops
  rather than admitting a pair above `max_dimer_bp`. The second is usually the
  binding one on a real pool -- measured at `max_dimer_bp` 3 the shipped pools
  support 29, 31 and 26 primers against panels of 200, 160 and 36. A short panel
  is reported with the reason; `--allow-dimer-relaxation` trades the dimer
  constraint for panel size. Guarded by
  `tests/test_delivered_panel_honours_the_dimer_limit.py`.
- `max_dimer_bp`: Longest complementary run tolerated between two different
  primers (default 3, maximum 7). The screen represents t-mers in a 4**8 code
  space, so 8 and above cannot be enforced and are refused by the schema rather
  than silently disabling the screen. A pool supports a bounded panel size at a
  given threshold: measured on the shipped pools, 3 supports 29, 31 and 26
  primers for S. aureus, E. coli and M. tuberculosis, and 4 supports 83, 72 and
  55. The shipped panels are larger than that. Selection therefore STOPS at the
  conforming size rather than growing the panel, because `num_primers` is a
  request; the 11 bp delivered heterodimer against a configured 3 came from the
  relaxation that used to be on by default.
- `allow_dimer_relaxation`: Let selection exceed `max_dimer_bp` when it stalls,
  instead of stopping (default false; `--allow-dimer-relaxation` on `optimize`).
  It trades the dimer constraint for panel size: on a 40-candidate fixture a
  request for 20 returns 12 primers with no violating pair when false, and 20
  primers with 25 violating pairs when true. Every admission is warned about by
  name. `clique` remains strict either way.
- `objective_scan_width`: How many panels the swap repair scores with the full
  objective per round (default 64; None restores an unbounded scan). It reaches
  only the `plan-pool` repair (`pool_planner`), the one caller that supplies the
  coverage bins the bounded scan needs; the `optimize` refinement passes no bins
  and so runs unbounded whatever this is set to, which is why it is an internal
  default rather than a params.json key. The scan
  is over candidates times panel, so a 2,000-candidate shortlist against a
  12-primer panel is 24,000 pairs. The cheap bin gain ranks them and only the
  leaders are scored, and the prescreen is not a new criterion -- it is what
  `refine_by_swaps` has always used when given no objective. Given a budget it
  cannot exhaust, widths 16 and 64 and an unbounded scan converge to the
  IDENTICAL panel on the Wolbachia pool at Jaccard 1.000, costing 64, 320 and
  17,913 objective evaluations. The stronger reason to ship a width is not the
  speed: without one the default budget truncated every size measured, landing
  at Jaccard 0.500 against that optimum, so the answer was wherever the budget
  ran out. The cheap pass is deliberately NOT charged against
  `swap_max_evaluations`, since charging it would rank a prefix of the pool and
  reintroduce the blindness the bound removes. Where no constraint binds the
  repair never runs and every width returns the same panel.
  ([measurement](../validation/scan_width_2026-09-17.md))
- `max_frontier_refills`: How many times a size row may widen the candidate
  frontier when it cannot satisfy its constraints (default 4; 0 restores the
  single-frontier behaviour). The inventory holds every candidate that cleared
  hard QC, 20,670 on the Wolbachia design against a 2,000 shortlist, and
  `advance()` returned False from the day it was written, so the rest could not
  affect any panel. Each refill doubles the frontier, so four reach that whole
  universe, and a row that already qualifies never refills: at floors of 40 and
  60 the delivered panel and the runtime are unchanged. At a floor of 100, which
  the shortlist cannot reach, the run examines all 20,670 and reports
  `inventory_exhausted` rather than `frontier_exhausted` after looking at under
  a tenth of what it was allowed to reach. The row carries `frontier_refills`
  and `candidates_exhausted`; the widened frontier is vetted through increment
  3's position check rather than assumed.
  ([measurement](../validation/frontier_refill_2026-09-17.md), which also
  records a pre-existing objective defect this makes reachable: two panels
  failing the same single constraint tie on violation COUNT, so coverage breaks
  the tie and the deciding metric drifts the wrong way.)
- **How failing panels are ranked**: `PoolObjective.shortfall`, not the NUMBER
  of violated constraints. Both objective-scored searches used
  `len(violations)`, so two panels failing the same single limit tied and
  coverage broke the tie, letting the deciding metric drift away from the limit
  it was chasing. Each shortfall term is relative to its own limit so a density
  floor and a site ceiling are comparable, terms sum, and it is zero exactly
  when `violations` is empty -- which is what keeps every feasible panel ahead
  of every infeasible one. A repair that does NOT succeed now returns the panel
  it was given, which is what makes the ordering safe: on a limit no panel can
  meet, chasing it would otherwise trade real coverage for a step toward a floor
  it never reaches. Measured on the Wolbachia pool at an unreachable floor,
  delivered density rose 20.9 to 28.8 and 14.6 to 19.2 for 2 points of coverage
  ([measurement](../validation/violation_magnitude_2026-09-17.md)). Not fixed:
  density still falls as the frontier refills, and that drift is the optimizer's
  own selection rather than the repair's.
- `max_dimer_dg`: Optional ADDITIONAL dimer floor in kcal/mol on the free
  energy of the longest complementary region between two primers, evaluated at
  the reaction temperature. Unset by default. Applied only to a pair
  `max_dimer_bp` has already passed, so it can make the screen stricter and
  never looser, and a configured floor forces the pairwise screen because the
  dense matrix codes t-mers and cannot express free energy.

  **Do not read it as a way to relax `max_dimer_bp`.** A -6 floor with no
  length cap admits 8 bp complementary runs, and the 11 bp delivered
  heterodimer this project recorded is what that looks like. Its use is the
  opposite: raise `max_dimer_bp` for a larger panel and keep a stability bound.
  Measured on 200-primer pools, `run <= 3` supports a greedy panel of 17 to 21
  while `run <= 5` with a -4 floor supports 50 to 77. At the shipped default a
  floor decides nothing at all, because every pair it rejects the run screen
  already rejects. Cost is 1.1x the run screen, not the O(n^2) problem the
  audit guessed. -6.0 follows Rychlik (1995); nothing validates it against a
  reaction
  ([measurement](../validation/dimer_stability_floor_2026-09-18.md)).

- `min_per_target_coverage`: Multi-genome runs only. Minimum coverage required
  on EVERY individual target, unset by default; 0.0 also means disabled. Set it
  and `optimize` prints a per-target table naming the starved targets.
  Aggregate coverage hides them: a panel covering one target 0.9 and another
  0.1 beats a balanced 0.5/0.5 panel on the mean, and nothing in selection
  balances across targets.

  **Repaired since 2026-10-02. This reverses a recorded decision, and the
  reason it rested on is gone.** It used to read: checked and reported,
  deliberately not repaired, because the repair scores candidate panels through
  `compute_metrics` and `compute_metrics` did not populate
  `per_target_coverage` -- that was filled in afterwards by `unified_optimizer`
  so all methods got it uniformly -- so a floor chased through the repair would
  have scored every candidate against an empty dict.

  `compute_metrics` now produces the per-target dict and a scalar
  `worst_target_coverage` from the same loop that produces `fg_coverage`
  (`core/target_coverage.py`, extracted because `base_optimizer` was at its
  size budget). The post-hoc population is gone rather than kept as a second
  definition of one number. So the key is a row in `pool_objective._LIMITS`
  read against `worst_target_coverage`, a field on `PoolConstraints`, and a
  member of `panel_acceptance.LIMIT_KEYS`: `optimize` attempts the one bounded
  repair and reports the outcome, exactly as for the other six limits. The
  measured loss it acts on is the reason the lever exists at all --
  [the diversity baseline](../validation/2026-10-02-diversity-baseline.md) Q2
  and Q3: under a pooled five-strain foreground the worst strain stays 0.24 to
  0.31 below the reference, and a held-out strain loses 0.004 to 0.32 with
  supergroup membership not predicting which (Phase 6c of the 2026-10-02
  diversity plan).

  It stays unset by default and 0.0 still means disabled, so no delivered panel
  moves unless it is set. `panel_acceptance.DISABLED_WHEN_ZERO` holds that
  rule: reading 0.0 as a floor of zero would build an objective for a run that
  asked for nothing, which is the one thing that moves a panel unasked.
  Verified on the packaged plasmid example with the key unset, against the same
  figures from the pre-existing path: the delivered primer, all five
  alternative sets, `fg_coverage`, `effective_fg_coverage`, the reach curve,
  `selectivity_density`, the gap statistics and `per_target_coverage` are all
  identical, and `worst_target_coverage` is the one field that appears.

  **Two guards, each pinned by a test.** An empty per-target dict with a floor
  requested is refused by `target_coverage.require_per_target`, because
  `check_per_target_coverage` answers "nothing to say" on an empty dict and
  that prints the same as "all clear". A target whose coverage could not be
  measured is absent from the dict and makes `worst_target_coverage` `None`,
  never the lowest of the targets that answered; `pool_objective._unmet` reads
  `None` as missing the limit, so a floor is refused rather than satisfied.

  **The figure is RECORD-CONFINED, and that reverses a first attempt within
  the same step.** 6c initially took the per-target dict from the loop that
  produces `fg_coverage`, because the plan said to expose it from there. That
  loop is `coverage.union_coverage`, which does not confine a window to the
  record holding its site; audit finding F3 of
  [the 2026-09-14 coverage audit](../validation/additives_coverage_audit_2026-09-14/README.md)
  records exactly that as a P1 error for target coverage on a fragmented or
  multi-chromosome reference, the 2026-09-14 plan records the fix as done, and
  `tests/test_coverage_windows_stop_at_record_edges.py` pins it. Measured on a
  500-contig 2 Mb draft with one site 100 bp inside each contig end: **0.775
  confined against 0.9996 unconfined**, so `min_per_target_coverage: 0.9` was a
  FALSE PASS -- 449,100 bp credited across joins a polymerase cannot cross. The
  plan's instruction is wrong for a figure a floor is compared against, and
  correctness wins over reusing one loop.

  So `per_target_coverage` and `worst_target_coverage` come from
  `coverage.confined_covered_bases`, the marking half of
  `compute_per_prefix_coverage` extracted so there is ONE implementation:
  `optimize` and `evaluate-set` now report the same quantity under the same key
  name, where before `optimize` could accept a panel at 0.9996 and
  `evaluate-set` report 0.775 for the same panel and reference. On the real
  1,870-record *Drosophila* index the two routes differed by +2.24 percent
  relative.

  `fg_coverage` is untouched and still unconfined (pinned bit-for-bit over 408
  input shapes against `origin/main`), so on a fragmented reference it is NOT
  the length-weighted mean of the per-target entries. Redefining the aggregate
  would move every recorded figure and every selection stage at once, which is
  a decision with its own measurement rather than a repair. The earlier claim
  that the inflation is bounded by `records x 2 x reach / length` is withdrawn:
  the bound holds but is vacuous where it matters, reading 1.5 on the
  500-contig case, and `min(1, ...)` is the honest form.

  **Computed only when something reads it.** The confined figure is a bitmap
  and a marking pass per foreground prefix, linear in the sequence, and an
  objective evaluation runs very many times per search. Measured on a 145 Mb
  two-prefix foreground (wMel plus *Drosophila* read as a target) it added
  about **+40 ms to a 220 ms evaluation, 18 percent**. Paying that so an unused
  figure could be reported is the wrong trade, so
  `target_coverage.confined_coverage_by_target` computes it only when a
  per-target floor is in force -- `OptimizerConfig.min_per_target_coverage`,
  resolved by `_build_optimizer_config`'s usual precedence, so the gate and the
  limit cannot disagree about whether a floor is set, and 0.0 counts as unset
  there too. A run with no floor gets `not_computed()`: `per_target` empty and
  `worst` `None`, never 0.0, so a floor cannot read a fabricated number out of
  it.

  The figure is still reported on every run. `target_coverage.attach_per_target`
  fills it in ONCE, on the delivered panel, through
  `coverage.compute_per_prefix_coverage` -- the same confined marking, the same
  quantity, the same function `evaluate-set` uses -- so the assessment, the
  summary JSON and the HTML report carry it whether or not a limit was set. It
  never overwrites, so the number a floor was enforced against is the number
  reported, and it re-reads the lengths so a zero-length prefix stays ABSENT
  rather than taking that function's 0.0.

  Measured three ways, interleaved against `origin/main` on the same machine
  (medians of 10 and 6 calls):

  | foreground | main | 6c, no floor | 6c, floor set |
  |---|---|---|---|
  | prepared Wolbachia pool, 1 prefix, 1.27 Mb | 34.1-36.2 ms | 33.8-36.7 ms | 34.2-36.4 ms |
  | wMel + *Drosophila* as targets, 2 prefixes, 145 Mb | 216-224 ms | **218-220 ms** | 255-260 ms |

  With no floor the per-evaluation cost is back at the pre-change figure; with a
  floor it is the full +40 ms, paid by the run that asked for it. On the 1.27 Mb
  pool the difference is below this machine's noise either way.

  An interval form clipping each window to its record would be O(sites) rather
  than O(length) and is still not built: `coverage.merged_window_intervals`
  deliberately refuses `record_starts` so a caller cannot change what it and
  `union_coverage` report, and a third marking implementation is the failure
  those docstrings warn about.

  **Unavailable under `coverage_geometry: directional`, not approximated.**
  `confined_covered_bases` marks `[pos-reach, pos+reach)`, which is the
  symmetric geometry and what `evaluate-set` reports; under `directional` a site
  reaches one way only and half the width. Reporting the symmetric number there
  would be the same class of error as reporting an unconfined one, and making
  the confined route geometry-aware would re-break the agreement with
  `evaluate-set` unless `compute_per_prefix_coverage`, `variant_sites` and
  `cli/iterate` moved with it -- paths outside this step. So under `directional`
  `per_target_coverage` is empty, `worst_target_coverage` is `None`,
  `TargetCoverage.unavailable` carries `DIRECTIONAL_UNAVAILABLE` as the reason,
  and a configured floor is REFUSED rather than reported as met -- by
  `require_per_target` with that reason, and by `pool_objective._unmet` reading
  the `None`. `attach_per_target` also declines, so no report substitutes a
  symmetric number. Stated in the schema text and the CLI help.

  `--min-per-target-coverage` previously carried an argparse default of 0.0 and
  now uses the `None` sentinel, so a configured value is not beaten on every
  run. It is also the only panel limit with a CLI flag, so
  `constraints_from_parameter` takes the run's flags and consults them before
  the params.json globals; without that the flag would print a per-target table
  and not be repaired, while the same value in the file would be. And because
  it steers the search, the flag must also move the run's IDENTITY: see
  `design_request.cli_overrides` below.

  **Setting it is a verdict change on a design that was passing.** A panel below
  the floor used to carry a `per_target_coverage_below_threshold` warning and
  `ok: true`; it is now a blocking violation with `qualified: false`, so
  `export` refuses it without `--allow-unqualified`. That is the existing
  contract for the other six panel limits, which this key has joined, and it is
  the point of enforcing a floor -- but it is a compatibility note for anyone
  already setting the key. The shape of the trade, measured on the packaged
  plasmid example at reach 100 with a floor of 0.5, is coverage up and
  specificity down: `fg_coverage` 0.3206 to 0.3783, `selectivity_density`
  4.6884 to 2.6305, six primers both ways. **That is one panel on one example
  and is not a recommendation**; the measurement that would support a default is
  the deferred rerun of the Phase 3 designs.

  **On a SINGLE-TARGET design this key is a minimum foreground coverage floor.**
  With one prefix `worst_target_coverage` is that prefix's own coverage, which
  equals `fg_coverage` on any single-record reference. That is the quantity
  `tests/test_the_coverage_floor_had_no_reachable_setting.py` retired a default
  for, and the schema, the CLI help and that file now say so. What stays absent
  is a floor on the POOLED figure of a multi-target design.

- `worst_target_coverage` on `PrimerSetMetrics`, `PoolMetrics`, in
  `step4_improved_df_summary.json` and in the HTML report's per-target table:
  the MINIMUM over `per_target_coverage`, and `null` / "not measured" when any
  target could not be measured. Every one of those outputs says it is a minimum
  over targets and what the absent case means, because a reduction over several
  measurements reads as a property of the panel otherwise. It is on
  `PoolMetrics` because `PoolObjective.violations` reads it -- that module
  carries only the fields something reads, and the objective's
  `getattr(metrics, metric, None)` default would otherwise have made the floor
  unmeetable on every panel while reading as a violated constraint.

  **What can make it unknown, exactly.** Through the pipeline only a
  non-positive `fg_seq_lengths` entry: `_gather_sites` seeds every foreground
  prefix, so `coverage_by_target`'s "no positions entry" branch cannot fire
  from `compute_metrics`, and `base_optimizer.get_primer_positions` catches
  bare `Exception` and returns an empty array, so an unindexed prefix or an
  HDF5 failure arrives as 0.0 coverage rather than as unmeasured. That fails
  safe for a floor -- 0.0 misses any positive one -- and it means the `None`
  path guards a shape the module can produce rather than a common event. The
  broad swallow is a separate, pre-existing defect in
  `core/base_optimizer.py::get_primer_positions`; `compute_per_prefix_coverage`
  is narrower, catching only `(KeyError, ValueError)` and saying why. Not
  narrowed here, because that changes what every existing design does with a
  damaged index.

- `design_request.cli_overrides` and `_CLI_OVERLAY_KEYS`: the flags that name a
  params.json key and carry `None` as their argparse default, overlaid onto the
  params FILE before a request is resolved. Found on 2026-10-02 through
  `min_per_target_coverage`, the first panel limit with a flag: it steered the
  search while `resolve_design_request` read the file alone, so
  `--min-per-target-coverage 0.5` and no flag at all recorded ONE
  `request_hash` and delivered different primers with opposite qualification
  verdicts, and `run_manifest.json` -- whose `resolved_params` is a verbatim
  copy of the file -- named the limit nowhere. Nine other flags had the same
  hole and are covered by the same list: `coverage_reach`, `polymerase`,
  `optimization_method`, `coverage_metric`, `allow_dimer_relaxation`,
  `refinement_method`, `seed` and the two swap budgets. `num_primers` stays out
  because `effective_design_request` overlays the effective size afterwards and
  must win; `data_dir` names a directory and `verbose` is not a design setting,
  and `CLI_OVERLAY_EXCLUDED` records both reasons so the ratchet in
  `tests/test_a_flag_that_changes_a_design_moves_its_identity.py` can tell a
  considered exclusion from a forgotten flag. The manifest carries the
  overrides in `extra.cli_overrides`, beside `effective_set_size`, rather than
  changing what `resolved_params` means.

  `coverage_metric` was the sharpest case of this and is now closed.
  `constraints_from_parameter` never set that field, so a request whose run
  selected on RAW coverage recorded `PoolConstraints(coverage_metric=
  "effective")` -- the dataclass default -- and `constraints` is hashed, so the
  overlay made the hash claim to cover the constraints faithfully while one of
  their fields was a placeholder. `_resolve_constraints` now carries a STATED
  metric onto the constraints, with `default_sources["coverage_metric"] =
  "request"`, and the hash moves with it. When the request does not state one,
  the field keeps its default and `default_sources` records "resolved at
  selection: effective with reaction conditions, raw without", so the record
  does not assert a choice nobody made. With no limit configured at all
  `constraints_from_parameter` returns `None` and there is no object to
  misdescribe.

- `max_sets`: How many distinct primer sets to offer, best first (default: 1 since 2026-12-16; 5 before. A plain `optimize` took 22.9 s at 1 and 82.3 s at 5 on wMel against Drosophila, set 0 identical).
  Alternatives are found by excluding the primers already chosen and selecting
  again, so each is a different set rather than a reordering. They are numbered
  in the `set_index` column of `step4_improved_df.csv`; set 0 is the one the
  metrics and the summary describe. Fewer than `max_sets` is normal on a small
  candidate pool.
- `iterations`: How many attempts to make when searching for those alternatives
  (default: 8). It deliberately does NOT bound the primary selection — doing so
  would cap how many primers a run can choose, so `iterations: 8` would quietly
  truncate a 96-oligo panel.

**Panel limits** (every one unset by default; all params.json only except the
last, which also has a CLI flag):

| Key | Holds | Needs a background |
|---|---|---|
| `min_selectivity_density` | occupancy-weighted fg load per base over bg load per base, at least | yes |
| `max_background_sites` | total host binding sites, at most | yes |
| `max_worst_hole` | largest foreground gap in bp (`max_gap`), at most | no |
| `max_mean_gap` | mean foreground gap in bp, at most | no |
| `max_evenness` | Gini of the PANEL's foreground gaps, at most (distinct from `max_gini`, which gates candidates) | no |
| `max_host_coverage` | fraction of the host within reach of a panel site (`bg_coverage`), at most | yes |
| `min_per_target_coverage` | `worst_target_coverage`, the minimum over the foreground targets, at least; 0.0 means disabled | no |

`core/panel_acceptance.py` reads them. **Set none and nothing changes**:
`constraints_from_parameter` returns None, no objective is built, and the
delivered panel is byte-identical to what it was. That is deliberate rather
than cautious -- no spacing threshold derived from the polymerase reach
separates the 18 published sets with wet-lab outcomes, the winners included, so
NeoSWGA must not pick one, and a fitted weight is wrong for one of the two
benchmarks either way. A user drawing a line is a different claim, and the
"What limits this panel" report is what tells them which properties had no
reference at all.

Set one and `optimize` prints a "Configured limits" table, attempts ONE bounded
repair through `pool_planner.repair_panel` (the same repair `plan-pool` uses, so
there is one in the codebase rather than two that can disagree), and reports
whether it succeeded. A repair that does not resolve the violation returns the
panel it was given: on a limit no panel can meet, chasing it trades real
coverage for a step toward a limit it never reaches. A background-measured limit
set without a background genome is refused rather than reported as satisfied.

`strand_coverage_ratio` and `strand_alternation_score` are deliberately NOT
constrainable. Both read 0.0 when measured zero and when the position cache
could not supply them, and nothing distinguishes the two, so a limit would
reject a panel for a missing measurement while reporting a violated constraint.
The dimer limit is outside for a different reason: it is a hard constraint on
the delivered panel, not a tradeable term.

**Application profiles** (`--application`). **On the default `hybrid` method
this changes nothing about what is selected** -- measured 2026-09-21, all four
profiles deliver an identical panel. The profile sets `tm_weight` and
`uniformity_weight`, both of which `HybridOptimizer` hands to a
`NetworkOptimizer` that nothing ever reads back; Stage 2 is
`_network_refine`, a method on the class itself, with no Tm or uniformity
term. The comment beside that construction claimed it was "the object that
performs refinement" and has been corrected. Known Issue 8's class again, in
`attach_search_config`'s shape: both ends exist and the path does not.

What the profile DOES still do: weight `normalized_score` when picking an
ensemble winner, and steer `--auto-size`. `network` reads `tm_weight`
properly. Setting either weight now warns
([measurement](../validation/selection_weights_are_inert_2026-09-21.md)).

Wiring them into `_network_refine` would move every delivered panel and is a
decision, not a repair -- more so because the Tm term is a Gaussian peaked at
`reaction_temp + 5` while `occupancy.site_occupancy` is monotone increasing in
Tm, so connecting it silently picks one of two unreconciled models. Its span
across oligo lengths is large: median `tm_score` on the plasmid pool runs
0.000014 at k=7 to 0.697 at k=9, 48,488-fold.

The table below is the weighting used to pick an ensemble winner:

| Application | Coverage Target | Specificity | Typical Size | Use Case |
|-------------|-----------------|-------------|--------------|----------|
| `discovery` | 90% | 60% | 10-15 | Pathogen discovery, maximize sensitivity |
| `clinical` | 70% | 90% | 6-10 | Diagnostics, minimize false positives |
| `enrichment` | 80% | 75% | 8-12 | Sequencing enrichment, balanced |
| `metagenomics` | 95% | 50% | 15-20 | Capture diversity |
