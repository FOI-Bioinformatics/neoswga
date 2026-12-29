# C. Binding, selectivity, coverage reach, filter-stage assumptions and simulation (prefix B)

Audit of main at 14fb415, 2026-12-29. Read-only. Scripts behind every
measurement are in `B/`
(`orient.py`, `gini_check.py`, `gini_filter.py`, `occ.py`, `conv.py`, `t.fa`), run
with `~/miniforge3/envs/neoswga313/bin/python`. No genome-scale run was made.

## 1. Scope: files read

Read in full or in the relevant part (all under `neoswga/core/` unless noted):
`occupancy.py`, `length_occupancy.py`, `selectivity.py`, `panel_regime.py`,
`coverage.py` (`site_spans`, `merged_window_intervals`, `polymerase_extension_reach`,
`product_reach`, `resolve_coverage_reach`, `resolve_extension_reach`),
`reach_calibration.py`, `coverage_geometries.py`, `target_coverage.py` (geometry),
`filter.py` (frequency gate, Tm window, `filter_extra`, Gini gate), `background_gate.py`
(verdicts), `background_evenness.py`, `strand_metrics.py`, `position_cache.py`
(`compute_strand_alternation_stats`), `primer_attributes.py` (Gini),
`utility.py` (`gini_exact`, `get_positional_gap_lengths`), `mismatch_counts.py`,
`kmer_tables.counts_for`, `kmer_counter.get_primer_list_from_kmers`,
`string_search.py` (position convention), `base_optimizer.py` (`compute_metrics`,
`_gather_sites`, `_effective_site_load`), `hybrid_optimizer.py` (polymerase presets,
`_build_network`), `network_optimizer.py` (`build_edges`, `_resolve_max_extension`),
`replication_simulator.py`, `stochastic_simulator.py`, `swga_simulator.py` (constants),
`simulation_fitness.py` (call sites), `efficiency_predictor.py`, `genome_analysis.py`,
`adaptive_filters.py` (GC helpers), `gc_adaptive_strategy.py`, `pipeline.py`
(step-2 call sequence, GC-adaptive block), `unified_optimizer.py` (simulation guard),
`registry/model_evidence.json`, `registry/views.py` output, `cli/commands.py`
(`calibrate-reach`, `predict-efficiency`).
Records consulted: `docs/validation/2026-10-02-position-dependent-mismatch.md`,
`reach_calibration.md`, `2026-09-23-reach-refit-directional.md`,
`2026-10-29-off-gap-gini.md`, `pool_selection_audit_2026-09-18.md`,
`docs/development/KNOWN_ISSUES.md` (9, 17, 25), `implementation-notes.md`,
the swga-chemistry skill's known-issues list (outside the repository) (items 10-20).

## 2. Findings

| ID | Sev | Title | Default path? |
|---|---|---|---|
| B1 | P1 | Candidates are judged in the counter's canonical orientation only; orientation-dependent 3' rules discard about 19% of k-mers whose reverse complement passes | yes |
| B2 | P1 (provisional) | Stage-2 amplification network connects divergent opposite-strand pairs as if they were convergent | yes |
| B3 | P2 | Filter Gini: an empty strand scores 0.0 (best) and is averaged in; small-n bound makes `max_gini` 0.7 unable to reject low-multiplicity candidates; linear mode ignores end gaps | yes |
| B4 | P2 | "Convergent gap" / strand-alternation metric counts divergent pairs and ignores same-strand runs | reported only |
| B5 | P2 | Uniform mismatch penalty 4.0 C is 2.5-5x below the repository's own interior-mismatch figure for a 12-mer; registry uncertainty "4-8 C" contradicts it | reported figures yes; hybrid selection no |
| B6 | P2 | `predict-efficiency` enrichment formula and "95% CI" have no source | no |
| B7 | P2 | `genome_analysis` counts N in the GC denominator and recommends PCR-range Mg2+ (0.5-2.5 mM) and k outside the phi29 range | no |
| B8 | P2 | Simulator kinetic constants unsupported; two citations in `replication_simulator` point to unrelated papers | no |
| B9 | P3 | Occupancy uses an equal-strand Tm (C/2) where primer is in vast excess; occupancy underestimated by a factor-2 in KC | reported/occupancy figures |
| B10 | P3 | Reach provenance stated three inconsistent ways; two docstrings keep the truncation mechanism audit F2 retracted; stale reach numbers in docstrings | documentation |
| B11 | P3 | Known Issue 25 headline "symmetric overstates fg_coverage" has no measured reference; under the repository's own calibration the symmetric 3 kb figure is the calibrated one | documentation |
| B12 | P3 | `calibrate-reach` fits a symmetric kernel and recommends `--coverage-reach` without naming the geometry | no |
| B13 | P3 | Unknown-as-zero in reporting helpers (`coverage_geometries._positions`, `selectivity_density_from_loads`, reach fallback 0) | reporting |
| B14 | P3 | Prior item 12 still open: `gc_adaptive_strategy` carries 167 / 200 nt/s | no |

---

### B1 (P1) Candidates are judged in canonical orientation only

- **File:line**: `kmer_counter.py:678-790` (loader iterates `kmer_tables.iter_table`, i.e. the
  canonical form only); `pipeline.py:1294` (`filter_extra` applied per candidate);
  `filter.py:514-535` (`_fails_gc_clamp` on `primer[-window:]`), `filter.py:633-637`
  (last-3 G/C rule).
- **Assumption**: the k-mer as the counter stores it (lexicographic minimum of the k-mer and
  its reverse complement, KMC/jellyfish `-C`) is the oligo to evaluate. A k-mer and its
  reverse complement bind exactly the same set of sites (one on each strand), have the same
  duplex Tm and the same GC, but have different 3' ends. The GC-clamp and 3'-terminal rules
  are orientation-dependent, so whether a binding-site set survives step 2 depends on an
  arbitrary lexicographic choice.
- **Reference**: none needed; this is internal logic. The clamp rule itself is a PCR
  convention (documented in `resolve_gc_clamp`).
- **Evidence** (`orient.py`, 20,000 random non-palindromic k-mers per length, default
  parameters, orientation-dependent rules only):

  ```
  k=8   both pass 11809  canonical fails/rc passes 3315  canonical passes/rc fails 3208  3' base of canonical {A:8782, C:6147, G:3821, T:1250}
  k=10  both pass 11255  canonical fails/rc passes 3757  canonical passes/rc fails 3770  {A:8821, C:6262, G:3649, T:1268}
  k=12  both pass 11196  canonical fails/rc passes 3816  canonical passes/rc fails 3776  {A:8681, C:6339, G:3735, T:1245}
  ```

  About 19% of binding-site sets are lost because the stored orientation fails while the
  other passes, and about 19% pass only because of the stored orientation. The delivered
  oligos inherit a 3'-base composition of roughly A 44%, C 31%, G 18%, T 6%, which is a
  property of the counter's tie-break rather than a design choice.
- **Reaches default path**: yes. count-kmers -> filter: `get_primer_list_from_kmers` ->
  `get_all_rates` -> `filter_extra` (`pipeline.py:1294`) -> step2_df.csv -> every later step.
- **Remedy**: evaluate both orientations of each canonical k-mer in `filter_extra` (and in
  self-dimer screening), keep the orientation that passes (or the better one by a stated rule),
  and key counts and position lookups by the canonical form so that orientation and counting
  stay separate. Pairwise dimer screening in step 4 is also orientation-dependent and would
  need the chosen orientation.
- **Changes delivered panels if fixed**: very likely (the candidate pool changes by tens of
  percent of its membership); not measured here.
- **Prior record**: none found (searched docs/ and core/ for canonical/orientation).

### B2 (P1, provisional) Stage-2 network ignores primer orientation

- **File:line**: `network_optimizer.py:316-326` (`build_edges`: an edge is added for every
  pair with `site1.strand != site2.strand` within `max_extension`); `hybrid_optimizer.py:1124-1140`
  (`_build_network`: own occurrences labelled `+`, reverse-complement occurrences `-`).
- **Assumption**: any two opposite-strand sites within reach can amplify each other.
- **Reference**: a site where the oligo occurs literally extends toward increasing
  coordinates and a reverse-complement site toward decreasing ones (the same convention
  `coverage.site_spans` documents and that I confirmed against `string_search.py:263`). Only a
  `+` site at the lower coordinate and a `-` site at the higher one face each other. A `-` site
  upstream of a `+` site is divergent: neither product reaches the other site. This is standard
  PCR/MDA geometry (from general knowledge; no single source needed).
- **Evidence**: code reading. With sites sorted by position, the loop connects `site1` to every
  later opposite-strand `site2` regardless of which strand is upstream, so roughly half of the
  edges in a random site layout are divergent pairs. On a circular target a divergent pair can be
  convergent the long way round, which the current code also does not model.
- **Reaches default path**: yes. `hybrid` Stage 2 `_network_refine` -> `_build_network` ->
  `algebraic_connectivity` / component sizes decide the delivered panel. This overlaps the
  optimizer reviewer's area; I report it because it is a geometry assumption.
- **Related**: the network reach is phi29's single-molecule processivity (70 kb, verified as
  ">70 kb" in Blanco et al. 1989 below) while measured MDA product is about 10 kb (Dean et al.
  2002, verified). Using processivity rather than product length for "can two primers form an
  amplicon" is a choice with no measurement behind it (unsupported, not wrong).
- **Remedy**: require `site1.strand == '+'` and `site2.strand == '-'` for `site1.position <
  site2.position` (plus the wrap case when `fg_circular`), then measure the delivered panel on
  the prepared wMel/Drosophila work directory against the current one.
- **Changes delivered panels if fixed**: probably; not measured, hence "provisional".
- **Prior record**: `pool_selection_audit_2026-09-18.md` lists "Convergent-orientation amplicon
  geometry" as "foreground network at about 70 kb" without noting that orientation is unchecked.

### B3 (P2) Filter Gini gate: empty strand, small-n bound, linear end gaps

- **File:line**: `utility.py:362-385` (`gini_exact([])` returns 0); `primer_attributes.py:198-218`
  (per-strand Gini; site minimum is forward+reverse combined); `primer_attributes.py:360-364`
  (strand Ginis averaged with `np.mean`); `utility.py:420-450` (linear gaps exclude both end
  gaps); `filter.py:1026` (`gini < max_gini`).
- **Assumption**: mean of the two per-strand gap Ginis measures evenness; a strand with no gap
  contributes 0.
- **Evidence** (`gini_check.py`, `gini_filter.py`):
  - `gini_exact([1,2,3,4]) = 0.25`, `[0,0,0,40] = 0.75`, equal gaps = 0 -- the formula is right.
  - `gini_exact([]) = 0` while `background_evenness.gini([]) = None`.
  - A 10-mer with three forward sites at 100/200/300 on a 1 Mb circular genome and no reverse
    site: per-strand `(0.666, 0)`, mean 0.333 -- passes 0.7 although every site sits inside
    200 bp. Linear mode (`fg_circular: false`): `(0.0, 0)` -- "perfectly even".
  - The Gini of n values is at most (n-1)/n, so a strand with three or fewer gaps can never
    exceed 0.667 < 0.7, and a one-strand primer's mean can never exceed 0.5. For low-multiplicity
    candidates (12-mers at the default frequency floor have a median of about 2 target sites per
    `filter.py:132-135`) the gate cannot reject anything.
  - `background_evenness.per_strand_gap_gini` already averages over MEASURABLE strands only,
    and its docstring explains why averaging a fabricated zero is wrong; the step-2 gate does
    exactly that. `2026-10-29-off-gap-gini.md:109-116` records that frequency filtering selects
    one-strand candidates at low multiplicity, which is the case this halves.
- **Reaches default path**: yes, step 2 `filter.get_gini` -> `primer_attributes.get_gini_from_txt`.
- **Remedy**: NaN for a strand with fewer than two sites and average only measurable strands
  (as `background_evenness` does); add the two terminal gaps in linear mode (record-aware on a
  multi-record prefix); state that the gate is inert below about four gaps per strand, or scale
  the threshold with n.
- **Changes delivered panels if fixed**: possibly (pool membership); not measured. P2 rather
  than P1 only because no effect on a delivered panel is demonstrated.
- **Prior record**: Known Issue 9 covers the NaN below `min_gini_sites` only.

### B4 (P2) The "convergent gap" metric is orientation-blind

- **File:line**: `position_cache.py:1012-1040` (gap recorded at every adjacent strand switch);
  consumers `strand_metrics.worst_convergent_gap:126-140`, `panel_regime._convergent_criteria:230-267`,
  report strand section.
- **Assumption**: the widest gap between adjacent opposite-strand sites is "the widest target
  stretch with no convergent pair".
- **Evidence** (`conv.py`, stubbed cache):
  - forward sites at 0, 100 kb, 200 kb and one reverse site at 200.1 kb on 1 Mb: reports
    `strand_alternation_gap_max = 100` bp although 200 kb holds no convergent pair;
  - one reverse site at 1,000 and one forward site at 2,000 (divergent only): reports 1,000 bp
    instead of "no convergent pair" (the module's own convention for that is the genome length).
- **Reaches default path**: reported only (log, summary, report, `panel_regime`); no score or
  limit reads it (Known Issue 18).
- **Remedy**: compute, for each `+` site, the distance to the next `-` site downstream (and wrap
  when circular); report the longest stretch not spanned by any convergent pair within reach.
- **Changes delivered panels**: no; changes a reported figure.

### B5 (P2) Uniform mismatch penalty 4.0 C against the repository's own 10-19 C

- **File:line**: `occupancy.py:51-55` (`DEFAULT_MISMATCH_PENALTY_C = 4.0`), `occupancy.py:111-124`,
  `occupancy.py:225-236`; `registry/model_evidence.json:253-264` ("roughly 4-8 C").
- **Assumption**: one mismatch lowers Tm by 4 C regardless of length, identity or position.
- **Reference**: `docs/validation/2026-10-02-position-dependent-mismatch.md:95-97` (this
  repository, measured with its nearest-neighbour mismatch walk): an interior mismatch costs
  10 to 19 C on a 12-mer. From memory, not re-read: internal single-mismatch ddG is about 1-4
  kcal/mol at 37 C (SantaLucia & Hicks 2004, Annu Rev Biophys Biomol Struct 33:415), and
  dTm is roughly ddG/|dS|, which for a 12-mer (|dS| about 0.2-0.25 kcal/mol/K) gives several
  to about 15 C. The 4-8 C range in the registry is a typical figure for 20-25-mers
  (extrapolated to short oligos).
- **Effect**: at phi29 30 C, 12-mers are near saturation (`length_occupancy.py:15`), so a 4 C
  penalty leaves single-mismatch sites almost fully bound; there are 3k of them per primer, so
  they dominate both loads. `selectivity_ratio` and `selectivity_density` in
  `step4_improved_df_summary.json`, `effective_fg_coverage`, the discrimination profile
  ("1.07 at phi29 30 C") and any `min_selectivity_density` limit rest on this number.
- **Reaches default path**: the reported selectivity figures, yes (`base_optimizer.compute_metrics`
  -> `_effective_site_load` -> `weighted_site_load`). Delivered `hybrid` panels: no, because
  background pruning is off by default (`hybrid_optimizer.py:177`) and Stage 1/2 do not read the
  loads; yes for `background-aware`, ensemble ranking via `normalized_score`, and panel limits.
- **Remedy**: correct the registry uncertainty to cite the repository's own measurement;
  consider a length-aware default or making `position-dependent` the default after a
  measurement; until then label selectivity figures as resting on an assumed 4 C.
- **Changes delivered panels if fixed**: not on default `hybrid`; yes on the paths above.

### B6 (P2) `predict-efficiency` enrichment and confidence interval

- **File:line**: `efficiency_predictor.py:331-338` (`predicted_enrichment = ml_enrichment *
  (1 + network_score)`, CI = x0.5 to x2), `efficiency_predictor.py:424-433`
  (`enrichment = 10 ** (ml_score * 2.5)`, 27 delta-G features set to 0.0), `:302-327`
  (hand-set weights and SYNTHESIZE thresholds).
- **Assumption**: a mean random-forest score maps to fold enrichment as 10^(2.5 s); a fixed
  factor-of-two band is a "95% CI".
- **Reference**: none in code, SCIENCE_CITATIONS.md or the validation records (unsupported).
  The interval is not a statistical interval of anything.
- **Reaches default path**: no (`neoswga predict-efficiency`, `cli/commands.py:487`), but it prints
  a SYNTHESIZE / DO_NOT_SYNTHESIZE recommendation a user can act on.
- **Remedy**: present it as a heuristic index without fold units, drop the "95% CI" label, and
  state the zeroed delta-G features in the output.
- **Prior record**: implementation-notes.md:490 records the failure-substitution fix, not this.

### B7 (P2) `genome_analysis` GC and recommendations

- **File:line**: `genome_analysis.py:43-56` and `:374-385` (denominator is all characters incl.
  N), `:76-140` (`at_content = 1 - gc`), `:613-634` (recommendations); same pattern in
  `adaptive_filters.py:411`, and `adaptive_filters.py:402` returns 0.5 for an empty sequence.
- **Evidence** (`t.fa` = `GGCCNNNN` + `ATAT`): `calculate_genome_gc` returns 0.3333; over
  unambiguous bases it is 0.5; `at_content` 0.667 counts N as A/T; `gc_std` 0.0 when the genome is
  shorter than one window (unknown reported as zero).
- **Recommendations**: `_recommend_additives` returns `mg_conc` 0.5-2.5 mM, the PCR range that
  prior item 3 records as corrected elsewhere to the phi29 buffer (10 mM); `_recommend_primer_length`
  returns 8-16 nt by GC class with no polymerase, so for phi29 "balanced" it recommends 10-14
  against the enzyme's 6-12.
- **Reaches default path**: no (`analyze-genome`, the `init`/wizard path, `cli/commands.py:58-61`).
- **Remedy**: count G+C over A+C+G+T; derive Mg2+ and k from the registry for the chosen enzyme.

### B8 (P2) Simulator constants and citations

- **File:line**: `replication_simulator.py:113-114` (docstring "Extension rate: 100-170 nt/s
  (Esteban 1993, Blanco 1989)" while the field is 53.0 at `:149`); `:146` `primer_binding_rate =
  1e-3` per s per site; `:166-178` citations; `stochastic_simulator.py:108-109` fixed
  `k_on = 1e6 M^-1 s^-1`, `k_off = 1e-2 s^-1`.
- **Verified in this session (PubMed)**:
  - "Paez et al. (2004) PNAS 101:6261-6266" (`:168`) is Heifetz & Wolfner 2004, a *Drosophila*
    reproductive-tract paper (PMID 15071179, [DOI](https://doi.org/10.1073/pnas.0401337101)). The
    Paez MDA paper is Nucleic Acids Res 32(9):e71 (PMID 15150323,
    [DOI](https://doi.org/10.1093/nar/gnh069)) and its abstract reports genome representation and
    fidelity, not a strand-displacement efficiency. `displacement_probability = 0.95` has no source.
  - "Kool (1998) Annu Rev Biophys Biomol Struct 27:1-44" (`:174`) is Perutz et al. 1998 on
    hemoglobin, pp. 1-34 (PMID 9646860, [DOI](https://doi.org/10.1146/annurev.biophys.27.1.1)).
    `displaced_strand_binding_boost = 3.0` has no source.
  - Blanco et al. 1989 J Biol Chem 264:8935 (PMID 2498321): abstract states chains "greater than
    70 kilobase pairs" on primed M13. It does not state an elongation rate, so 53 nt/s could not be
    verified from the abstract (not determined, see section 5).
- **Unsupported**: `k_off = 1e-2 s^-1` with `k_on = 1e6` fixes Kd at 10 nM for every primer at
  every temperature unless a mechanistic factor moves it; a 10-12-mer at 30 C is far from that in
  general. `k_on` of 1e6 M^-1 s^-1 is a typical order for oligonucleotide hybridisation (from
  memory). Outputs are printed as "Simulated enrichment: Nx" (`cli/pipeline.py:1170`) and "Mean
  enrichment" (`cli/simulate.py:79`) without a statement that they are relative.
- **Reaches default path**: no. `validate_with_simulation` is False by default
  (`hybrid_optimizer.py:452`, `unified_optimizer.py:1518`), simulation runs after selection and
  does not change it; `simulate` and `--validate-simulation` are opt-in.
- **Remedy**: correct or remove the two citations, fix the docstring rate, mark both simulators'
  outputs as relative, and record the constants in `model_evidence.json`.

### B9 (P3) Occupancy uses an equal-strand Tm where primer is in excess

- **File:line**: `occupancy.py:127-156`; Tm from `thermodynamics.py:353-358` / `:540-544`
  (`effective_conc = primer_conc / 2`, or `/4` for self-complementary).
- **Assumption**: theta = 1/(1+exp((dH/R)(1/T - 1/Tm))), Tm at C/2.
- **Reference** (from memory, standard two-state treatment): with primer in large excess over
  sites, theta = K C/(1 + K C) with C the free primer concentration. This van't Hoff form is
  exact for that case if Tm is defined by K(Tm) C = 1. With Tm defined at C/2, K C = 2 at the
  code's Tm. Separately, for a self-complementary duplex SantaLucia (1998) uses C_T/1, not C_T/4
  (from memory); that line belongs to the Tm reviewer.
- **Evidence** (`occ.py`, 0.5 uM): at the code's Tm, code 0.500 against primer-excess 0.667;
  at Tm+4, 0.186 against 0.314 (ACGTTGCAAC). Equivalent to a Tm offset of roughly 1.5-2 C. Units
  (R = 1.987 cal/mol/K, dH kcal -> cal, Kelvin) and sign are correct.
- **Reaches default path**: occupancy-weighted reported figures and diagnostics; not hybrid
  selection. Target depletion is ignored, which is reasonable (sites are pM-fM against uM primer).
- **Remedy**: compute occupancy as K C/(1+K C) from dG(T) and the configured per-oligo
  concentration (or define the occupancy Tm at C), and route the self-complementary case to the
  Tm reviewer's fix.

### B10 (P3) Reach provenance and stale reach text

- `registry/model_evidence.json` `reach_phi29` note: "No reading of it identifies a reach.
  Nothing in this repository has measured it", source empty. But `docs/validation/reach_calibration.md`
  fitted 3.0-4.5 kb symmetric by reproducing the 60-75% 10x breadth Clarke et al. 2017 measured for
  one *Wolbachia* set. One published outcome is weak evidence, but it is evidence, and the registry
  should cite it.
- `coverage.py` `resolve_coverage_reach` docstring (about lines 663-667) and `reach_calibration.py:9-11`
  still describe reach as how far a product extends "before a neighbour's strand displacement
  truncates it", the mechanism `product_reach` and `polymerase_extension_reach` record as wrong
  (audit F2, 2026-09-14).
- `polymerase_extension_reach` docstring lists klenow ~1.5 kb realistic and 10 kb processivity; the
  registry gives 500 and 40. Registry `bsu` has `typical_amplicon_length` 1000 against processivity
  50, and `bst` product_length 2000 against `bst3.0` 1000 with the same processivity.
- Not on the default phi29 path except as documentation.

### B11 (P3) Known Issue 25 headline

- KNOWN_ISSUES 25, CLAUDE.md and `coverage_geometries.py:1-10` state that the symmetric window
  "overstates fg_coverage by 1.3x to 1.9x". The ratio is symmetric/directional at the SAME reach
  parameter. The repository's only calibration fitted the reach under the symmetric window to a
  measured breadth (`2026-09-23-reach-refit-directional.md`): at 3 kb the symmetric figure for
  `TmL/Even` is 0.62, inside the measured 0.60-0.75 band, while the directional figure at 3 kb is
  0.48, below it. On that evidence the symmetric 3 kb figure is the calibrated one, and neither
  number "overstates" a measured quantity. The KI text discloses the fit further down, so this is
  wording, not a hidden error. Suggested wording: "credits 1.3-1.9x more bases than the
  directional window at the same reach".

### B12 (P3) `calibrate-reach` output carries no geometry

- `reach_calibration.predicted_depth:120-160` uses a symmetric triangular kernel around every
  site (both strands pooled, `cli/commands.py:303-305`), and the table ends "Use with: neoswga optimize
  ... --coverage-reach N" (`reach_calibration.py:411`). A user running `coverage_geometry:
  directional` would apply a symmetric half-width, about 1.5x smaller than the directional
  equivalent per the refit record. No BAM exists here, so this path has never run on real data.
  Remedy: name the geometry in the output, or fit a directional kernel too.

### B13 (P3) Unknown-as-zero in reporting helpers

- `coverage_geometries.py:56-65`: a failed `get_positions` contributes no sites; the docstring
  says it "is not counted as binding nowhere", which is what the code does. `:200`: reach falls
  back to 0 when the metrics carry none.
- `selectivity.py:69-71`: a missing genome length returns 0.0 (worst value, so a limit fails
  rather than passes, but it violates the project's own rule).
- `base_optimizer.py` `compute_metrics`: `bg_coverage = 0.0` when there is no background length.
- Reporting only. Remedy: return None and let callers render "not measurable".

### B14 (P3) Prior item 12 still open

- `gc_adaptive_strategy.py:217` (`extension_rate=167.0`, phi29) and `:241` (200.0, equiphi29)
  against the registry's 53 / 200. The value reaches only the printed recommendation
  (`gc_adaptive_strategy.py:342`) and the wizard; `genome_gc` defaults to None
  (`parameter.py:614`), so the GC-adaptive block does not run on the default path.

## 3. Re-verification of prior open items (skill file items 10-20, my area)

| Item | Status | Evidence |
|---|---|---|
| 11 GC-adaptive path swaps enzyme and leaves windows behind | changed / fixed in substance | `pipeline.py` GC-adaptive block now calls `parameter.retune_for_polymerase` and keeps pinned k; the dead temperature branch is gone (comment at the block). Not re-tested. |
| 12 `gc_adaptive_strategy` second polymerase table, 167 nt/s | still open (display only) | B14 |
| 14 Six meanings of coverage | partly changed | `target_coverage` now gives the record-confined per-target figure and `fg_coverage` remains unconfined by decision (documented). The 0.95 floors in `dominating_set_adapter` and pruning were not re-checked (optimizer reviewer). |
| 15 Selection reach vs reporting reach; override reaches only one | changed | Reaches still differ by design (3 kb selection, 10 kb `headline_coverage`, `product_reach` from registry). `per_target_coverage` is now computed inside `compute_metrics` through `_coverage_over_prefixes` with the run's reach (`target_coverage.py` docstring), so `--coverage-reach` reaches it. Not independently tested. Neither reach has a BAM measurement; one published-breadth calibration exists (B10). |
| KI 8 note: network used phi29's 70 kb for every polymerase | fixed | `network_optimizer._resolve_max_extension:1450-1458` and `hybrid_optimizer.POLYMERASE_PRESETS:105-117` derive `max_extension` from registry `processivity_bp` (bst 2,000, klenow 40). Orientation is a separate defect (B2). |

Items 10, 13, 16-20 are outside this area.

## 4. Verified correct

- `occupancy.site_occupancy`: R = 1.987 cal/mol/K, dH converted kcal -> cal, temperatures in
  Kelvin, negative dH gives theta -> 1 below Tm, exactly 0.5 at Tm; exponent clamp changes no
  answer (`occ.py`). Correct as a van't Hoff two-state form (see B9 for the concentration).
- Mismatch class counting (`mismatch_counts.py`): canonical lookups sum both strands, consistent
  with the position index's `both`; classes are disjoint. A palindromic k-mer is counted once per
  occurrence on both fg and bg, so ratios are unaffected (a two-fold undercount of absolute sites
  for palindromes only).
- `kmer_tables.counts_for` returns 0 for every absent requested k-mer, so the frequency gate never
  sees None on the default path; fg and bg are looked up under the same canonical form.
- Frequency normalisation: canonical count / summed genome length for both fg and bg; the
  4^(10-k) scaling matches random-sequence expectation for the floor; the bg-ceiling scaling is a
  documented trade-off with its applied value logged.
- `selectivity_density_from_loads` divides by summed record lengths, which is correct for a pooled
  background and a multi-record target; the count-ratio/density distinction (Known Issue 6) is
  implemented as documented.
- `coverage.site_spans` directional convention matches the scan's leftmost-coordinate positions
  (`string_search.py:263`): own occurrence extends right, reverse complement extends left.
- `gini_exact` and `background_evenness.gini`: [1,2,3,4] -> 0.25, [0,0,0,40] -> 0.75, equal -> 0
  (hand-computed). `background_evenness.per_strand_gap_gini` correctly skips unmeasurable strands.
- Circular gap lengths: sites 10, 20, 30 on 100 bp give [10, 10, 80].
- Literature (verified in this session via PubMed): phi29 synthesises chains >70 kb on primed M13
  (Blanco et al. 1989, J Biol Chem 264:8935, PMID 2498321); MDA average product length >10 kb
  (Dean et al. 2002, PNAS 99:5261, [DOI](https://doi.org/10.1073/pnas.082089499)), which supports
  `product_length` 10,000 for phi29 and the 70 kb processivity.
- Simulators and `simulation_fitness` do not feed selection on the default path.

## 5. Not determined

- Whether B1, B2 and B3 change delivered panels, and by how much. Settle by running `filter` +
  `optimize` on the prepared `examples/wolbachia_pool_design/work` with each fix in a scratch
  checkout, one run at a time (outside this audit's memory limit and read-only rule).
- The single-mismatch dTm for 6-12-mers from primary data (SantaLucia & Hicks 2004; Allawi &
  SantaLucia 1997-1998) was quoted from memory, not re-read; the repository's 10-19 C figure rests
  on a mismatch table its own record calls "not independently verified".
- The source of phi29's 53 nt/s: the Blanco 1989 abstract does not state a rate; the full text
  (or another kinetic study) would settle it.
- `equiphi29` processivity 80 kb, `bst` 2 kb and `reach_equiphi29` 4 kb: no source found in the
  registry; not checked against vendor or primary literature.
- Whether a 70 kb network reach or the ~10 kb product length is the better quantity for
  connectivity (B2 related); needs an amplification measurement this repository does not have.
