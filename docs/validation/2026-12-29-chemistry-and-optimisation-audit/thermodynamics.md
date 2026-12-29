# Area A: Thermodynamics (prefix T)

Audit of neoswga main at 14fb415, 2026-12-29. Read-only; all checks run from
`t_work/` with
`~/miniforge3/envs/neoswga313/bin/python` (Biopython 1.88 available, primer3 not).

## 1. Scope: files read

In full or in the relevant parts, under `neoswga/core/`: `thermodynamics.py`,
`melting_temp.py`, `three_prime_stability.py`, `secondary_structure.py`, `dimer.py`,
`dimer_matrix.py`, `lazy_dimer.py`, `dimer_validator.py`, `dimer_network_analyzer.py`
(skimmed), `hybrid_thermo_screen.py`, `thermodynamic_filter.py`, `mismatch_sites.py`,
`mismatch_model.py`, `mismatch_counts.py`. Followed into: `reaction_conditions.py`
(constructor, `calculate_effective_tm`, `build_reaction_conditions`), `parameter.py`
(salt/primer defaults), `occupancy.py`, `filter.py` (Tm gate, self-dimer gate),
`base_optimizer.py` (`_effective_site_load`, `compute_metrics`, `_estimate_tm`),
`pool_metrics.py`, `hybrid_optimizer.py` (Stage 0 gate), `registry/polymerases.py`
(`thermo_filter`, Tm windows), `network_optimizer.py` (Tm fallback),
`primer_attributes.py`, `pipeline_qa_integration.py`, `advanced_features.py` (thermo part),
`export.py` (Tm). Records: `registry/model_evidence.json`, `docs/SCIENCE_CITATIONS.md`,
`docs/validation/chemistry_model_evidence.md`, `dimer_stability_floor_2026-09-18.md`,
`2026-10-02-position-dependent-mismatch.md`, and the swga-chemistry skill's known-issues list (outside the repository).

Scripts behind the evidence (scratchpad, `t_work/`): `tm_compare.py`, `gate_flip.py`,
`ss_check.py`, `stage0_rate.py`, `mm_dtm.py`, `misc.py`, `bio_tables.py`.

## 2. Findings

| ID | Sev | Title | Default path? |
|---|---|---|---|
| T1 | P1 | Mg2+ salt correction is a sodium-equivalence formula attributed to Owczarzy 2008, which uses no equivalence; default Tm sits 1-5 C below Owczarzy 2008 and the step-2 Tm gate verdict changes for 5-11% of k-mers | yes |
| T2 | P2 | Strand-concentration term assumes equal strand concentrations (C/2); primer is in large excess over template sites (term ~C) | yes |
| T3 | P2 | Uniform `mismatch_penalty` 4.0 C is 3-5x smaller than the internal-mismatch shift the codebase's own NN mismatch set implies for 8-12-mers | yes (recorded as `assumed`) |
| T4 | P2 | `secondary_structure` energies are roughly doubled (each stack scored as a whole 4-mer duplex; hairpin stems duplicated), salt-independent, and use non-DNA loop penalties | no (equiphi29/bst Stage 0, `--enable-qa`, analyze-dimers) |
| T5 | P2 | Thermodynamic screen substitutes 0.0 for failed homodimer/hairpin/heterodimer evaluations, and the Stage-0 cache returns every candidate when none passed | no (equiphi29/bst, multi-genome) |
| T6 | P3 | Self-complementary Tm uses C/4 instead of C (SantaLucia 1998): 4.4 C low | no (palindromes removed by self-dimer gate) |
| T7 | P3 | Symmetry correction in `compute_free_energy_for_two_strings` (copied into `mismatch_model`) tests a string palindrome, not self-complementarity | no |
| T8 | P3 | Citations and registry entries for the Tm model are inaccurate (0.368 source, init source, mismatch-table source, Mg units, "matches exactly") | n/a (documentation) |
| T9 | P3 | 3' stability: energy-score bins unreachable for a 5-mer; terminal-A exclusion and efficacy claims unsupported | no (`--enable-qa`, analyze-stability) |
| T10 | P3 | Hairpin search skips 9-mers (off-by-one); hairpin "Tm" uses a bimolecular, 37 C-referenced back-conversion | no |
| T11 | P3 | `calculate_binding_probability` uses a standard-state dG with no concentration term, so it returns ~1 for any primer | no (RF enhanced features) |
| T12 | P3 | Dead or frozen thermodynamic code: deprecated additive Tm batch, melt shim's total-Mg, network Tm fallback | no |
| T13 | P3 | Default buffer: 50 mM Na+ and 0 dNTP do not describe the phi29 buffer the defaults otherwise follow | yes (small) |

---

### T1 (P1) Mg2+ correction: an unsourced Na-equivalence, labelled Owczarzy 2008

- **Where**: `thermodynamics.py:441-447` (`calculate_salt_correction`), `:524-529`
  (`_calculate_tm_entropy_salt`); registry `model_evidence.json:40-50`
  (`salt_correction_magnesium`); `docs/SCIENCE_CITATIONS.md:36`.
- **Code assumes**: `[Na+]eq = [Na+] + 3.3*sqrt([Mg2+])` (both in M), then the
  SantaLucia entropy correction `dS += 0.368 (L-1) ln[Na+]eq`. Comment, docstring,
  registry and SCIENCE_CITATIONS all attribute the equivalence to Owczarzy et al. (2008).
  The registry gives units "mM sodium equivalent per sqrt(mM magnesium)"; in mM the
  code's coefficient is 104, not 3.3.
- **Reference**: Owczarzy R, Moreira BG, You Y, Behlke MA, Walder JA (2008) Biochemistry
  47:5336-5353, [doi:10.1021/bi702363u](https://doi.org/10.1021/bi702363u). According to
  PubMed (abstract, VERIFIED this session) the paper develops "an empirical correction
  function" accounting for ion concentration, GC content and length, with a regime rule:
  monovalent ions dominate when sqrt([Mg2+])/[Mon+] < 0.22 M^-1/2. That function is a
  1/Tm correction with coefficients a-g and ratio-dependent adjustments (Eq. 16; the form
  `melting_temp.py:203-222` and Biopython `saltcorr=7` implement). It is not a sodium
  equivalence. The equivalences in the literature are von Ahsen et al. (2001) Clin Chem
  47:1956, 120*sqrt([Mg]-[dNTP]) in mM (about 3.79 in M units), and Mitsuhashi (1996),
  about 4*sqrt in M (both FROM MEMORY). I could not identify a source for 3.3.
  At the default phi29 buffer the ratio is sqrt(0.010)/0.050 = 2.0, the mixed regime
  (0.22-6) where Owczarzy 2008 applies its adjusted a, d, g; the abstract names 1.5-5 mM
  Mg2+ as the typical PCR range, so 10 mM is outside the range it singles out
  (whether 10 mM was inside its data set is FROM MEMORY: I recall 0.5-600 mM Mg2+ and
  15-30 bp duplexes; not verified).
- **Evidence**: `tm_compare.py` compares the code against an independent SantaLucia/
  Owczarzy-2008 implementation and Biopython `Tm_NN(..., saltcorr=7)` at 50 mM Na+,
  10 mM Mg2+, 0.5 uM per strand (the default `ReactionConditions`). The two Owczarzy
  implementations agree within 0.2 C; dH and dS agree exactly with the code.

  | seq | code effective Tm | Owczarzy 2008 (same C/2 term) | difference |
  |---|---|---|---|
  | ATCGATGC | 26.85 | 29.97 | -3.1 |
  | GACTTCAG | 21.49 | 24.54 | -3.1 |
  | ACGTCAGTGA | 40.94 | 42.94 | -2.0 |
  | ATTCGGACTA | 34.29 | 36.26 | -2.0 |
  | ACTGATCGTACG | 47.26 | 48.25 | -1.0 |
  | GACCTAGTTAGC | 43.43 | 44.53 | -1.1 |

  `gate_flip.py`, 4,000 random non-palindromic k-mers per length, phi29 window 20-50 C:

  | k | pass, code | pass, Owczarzy 2008 | verdict differs | median Owc08 - code |
  |---|---|---|---|---|
  | 6 | 0.040 | 0.108 | 6.8% | +4.9 C |
  | 8 | 0.696 | 0.804 | 11.2% | +3.2 C |
  | 10 | 0.939 | 0.899 | 4.8% | +2.0 C |
  | 12 | 0.631 | 0.563 | 6.8% | +1.1 C |

  The offset is length dependent, so it is not absorbed by moving a fixed window.
- **Reaches default path**: yes. `filter.filter_extra` (`filter.py:593`) ->
  `ReactionConditions.calculate_effective_tm` -> `thermodynamics.calculate_tm_with_salt`
  (method `entropy`) -> `_calculate_tm_entropy_salt`. The same Tm feeds
  `occupancy.weighted_site_load` (selectivity and `selectivity_density` in
  `base_optimizer.compute_metrics:1231` and `pool_metrics.py:173`), the reported mean
  Tm (`selection_weights.effective_tm`) and the exported Tm (`export.py:126`).
- **Remedy**: either implement Owczarzy 2008 Eq. 16 with the ratio rule on free Mg2+
  (Biopython's implementation is a check), or keep the formula and record it as
  unsourced/`assumed`, correct the citation in four places and the registry units. Either
  way the Tm window (itself unsourced) should be re-examined against the chosen model.
- **Changes delivered panels if fixed**: yes; it changes which candidates pass the step-2
  gate and every occupancy weight. Which model is closer to the truth for 6-12-mers in
  10 mM Mg2+ at 30 C is not established (section 5).

### T2 (P2) Concentration term assumes equal strands

- **Where**: `thermodynamics.py:353-358`, `:541-544`.
- **Code assumes**: `Tm = dH / (dS + R ln(C/2))` for a non-self-complementary primer,
  i.e. primer and complement at equal concentration C each (CT/4 with CT = 2C).
- **Reference**: for A + B with [A] >> [B], the term is R ln([A] - [B]/2) ~ R ln([A])
  (SantaLucia 1998 PNAS 95:1460; SantaLucia & Hicks 2004; FROM MEMORY, standard result).
  SWGA primers (0.5 uM each by default) exceed any genomic site by orders of magnitude.
- **Evidence**: switching to the excess-primer term raises Owczarzy-2008 Tm by a further
  1.6-2.2 C (`tm_compare.py`, last columns). Combined with T1, the gate verdict differs
  for 12.3% / 18.4% / 10.6% / 15.1% of k=6/8/10/12 (`gate_flip.py`). It also shifts the
  meaning of `occupancy.site_occupancy`: theta = 0.5 at Tm holds only for the
  concentration term Tm was computed with, so occupancy is underestimated by the same
  amount.
- **Reaches default path**: yes, same call path as T1.
- **Remedy**: use C (x = 1) for primer-template binding, keep C/4 only where a symmetric
  duplex is intended; record the convention in the registry. This is a modelling choice,
  so it should be decided together with T1 and the Tm window.
- **Changes panels if fixed**: yes (gate and occupancy).

### T3 (P2) Uniform mismatch penalty vs the codebase's own NN mismatch set

- **Where**: `occupancy.py:52-56,111-124`; registry `mismatch_penalty` (status `assumed`,
  uncertainty "a single internal mismatch costs roughly 4-8 C").
- **Code assumes**: every mismatch lowers Tm by 4.0 C regardless of identity, position
  or oligo length.
- **Reference**: Allawi & SantaLucia (1997-1998) and Peyret et al. (1999) internal
  mismatch NN parameters, as carried in `DELTA_G_MISMATCH` (values checked against
  Biopython's `DNA_IMM1` in this session, see section 4). No source is given for 4-8 C.
- **Evidence**: `mm_dtm.py`, 300 random primers per length, every internal single
  mismatch, through the shipped `mismatch_model.mismatch_delta_tm`, default conditions:

  | k | median dTm | 10-90% | mean occupancy at 30 C: perfect / uniform 4 C / NN shift |
  |---|---|---|---|
  | 8 | -18.5 C | -27.7 to -12.5 | 0.293 / 0.177 / 0.010 |
  | 10 | -15.1 C | -22.5 to -10.1 | 0.829 / 0.700 / 0.239 |
  | 12 | -12.6 C | -18.9 to -8.5 | 0.988 / 0.960 / 0.707 |

  The 2026-10-02 record already notes "4.0 C against 10 to 19 C on a 12-mer" and that the
  position-dependent model did not rank three studies' outcomes better. What is not
  recorded is that the registry's uncertainty range is contradicted by the tables the
  code carries. The direction partly offsets T1/T2 (both understate occupancy), so the
  net effect on a delivered panel is not determined.
- **Reaches default path**: yes. `occupancy.weighted_site_load` (uniform branch) ->
  `base_optimizer._effective_site_load` -> `selectivity`, `selectivity_density`.
- **Remedy**: correct the registry uncertainty to state what the NN set implies for
  8-12-mers; consider a length-dependent uniform value; any change needs the outcome
  comparison of the 2026-10-02 record repeated.
- **Changes panels if changed**: likely, through selectivity; not measured.

### T4 (P2) `secondary_structure` energies roughly doubled and salt-blind

- **Where**: `secondary_structure.py:175-189` (heterodimer stack),
  `:460-473` (hairpin stem), `:52-64` (loop penalties).
- **Code assumes**: (a) each base-pair step's energy is
  `calculate_enthalpy_entropy(stack1 + stack2)`, where `stack2 == stack1` for a matched
  pair, so one step is scored as a whole 4-mer duplex (initiation, terminal-AT terms,
  three stacks, possibly symmetry); (b) a hairpin stem is
  `stem5 + reverse_complement(stem3)`, which for a perfect stem is `stem5+stem5`, a duplex
  of twice the stem length with bimolecular initiation; (c) hairpin loop penalties
  5.6/5.0/5.2/5.4 kcal/mol for 3-6 nt.
- **Reference**: one NN stack per step (SantaLucia 1998). DNA hairpin loop initiation
  dG37 approx. 3.5/3.5/3.3/4.0 kcal/mol for 3/4/5/6 nt (SantaLucia & Hicks 2004 Table 4;
  FROM MEMORY). The shipped values match neither these nor (as far as I recall) the RNA
  Turner set they are attributed to.
- **Evidence**: `ss_check.py`, 30 C:
  - perfect 10-mer duplex: predictor -25.76 vs NN -12.65 kcal/mol; 12-mer -25.27 vs -14.56;
  - a 4-bp GCGC run between two primers: -11.84 vs -4.81 (beyond the -10 Stage-0 limit);
  - per-step energy for a GC step: -4.81 vs single stack -2.40;
  - hairpin GCG-AAAA-CGC: -4.55 (fails the -3.0 limit); stacks-only stem -4.76 plus a DNA
    loop 3.5 gives about -1.3 (passes); the same record reports Tm -21.96 C, stable=False.
  - `stage0_rate.py`: 37 of 400 random 12-15-mers at 42 C fail hairpin dG < -3.0 under the
    code; 0 of 400 under perfect-stem stacks + DNA loop.
  - Energies do not depend on salt: homodimer and hairpin dG identical at Mg 0/10 mM and
    Na 50/1000 mM. `hybrid_thermo_screen._thermo_criteria`'s docstring says passing the
    configured Mg2+ fixed these energies; it changes only the `tm` field.
- **Reaches default path**: no. Reached by `hybrid_optimizer` Stage 0 when
  `poly_config.thermo_filter` is true (equiphi29, bst, and the other `thermo_filter=True`
  registry entries) via `ThermodynamicFilter.analyze_primer` -> `check_homodimer` (limit
  -10) and `check_hairpins` (limit -3.0); by `--enable-qa` (dimer-hub removal through
  `dimer_network_analyzer`); by `analyze-dimers`.
- **Remedy**: score one NN stack per step with an initiation term once per duplex; build
  hairpin stems from stacks only with DNA loop parameters (or call an established
  folding library); apply the configured salt correction; then re-derive the -10/-3
  limits, which were set on the inflated scale.
- **Changes panels if fixed**: yes on equiphi29/bst designs (Stage-0 survivors).

### T5 (P2) Failed structure evaluations become 0.0

- **Where**: `thermodynamic_filter.py:244-246, 264-266` ("Assume no dimer on error"),
  `:535-537` (serial heterodimer path; the parallel path at `:62-74` raises),
  `hybrid_thermo_screen.py:219` (`return kept if kept else list(candidates)`).
- **Code assumes**: a failed homodimer/hairpin/heterodimer calculation means no structure;
  an empty subset of a cached screen means "keep everything".
- **Reference**: project rule "Unknown is not zero, and not success" (CLAUDE.md); the
  sibling function `_thermo_filter_candidates` states "The empty result stands".
- **Evidence**: code reading; the serial and parallel heterodimer paths give different
  outcomes for the same exception.
- **Reaches default path**: no (equiphi29/bst Stage 0; heterodimer branch only on
  `multi_genome_pipeline`, since hybrid passes `check_heterodimers=False`).
- **Remedy**: raise `ModelEvaluationError` as `_check_heterodimer_pair` does; return the
  empty list from the cache branch.
- **Changes panels**: only when an evaluation fails or a subset screens empty.

### T6 (P3) Self-complementary concentration term

- **Where**: `thermodynamics.py:353-356`, `:541-542`.
- **Code assumes**: C/4 for a palindrome (comment: "For self-complementary sequences,
  [primer] = Ct/4").
- **Reference**: SantaLucia (1998): x = 1 (CT) for self-complementary, x = 4 for
  non-self-complementary at equal concentrations (FROM MEMORY; Biopython uses `dnac1`
  for selfcomp, consistent).
- **Evidence**: ACGTACGT at 1 M: code 28.66 C, independent 33.10 C (`tm_compare.py`).
- **Reaches default path**: no. `filter.py:632` rejects any primer with a self-
  complementary run > `max_self_dimer_bp` (4), which every palindrome of length >= 6 has.
  Reporting paths for user-supplied primers (evaluate-set, export Tm) are affected.
- **Remedy**: use C for palindromes; fix the comment. **Panels**: no change by default.

### T7 (P3) Wrong symmetry test in the mismatch dG walk

- **Where**: `thermodynamics.py:934-936`; reproduced deliberately in
  `mismatch_model.py:218-225` (whose comment already flags it as unverified).
- **Code assumes**: `complement(x) == reverse(y)` identifies a symmetric duplex.
- **Evidence** (`misc.py`): ACGT and ACGCGT (self-complementary) get no correction; ATTA
  and ACGTTGCA (not self-complementary) get +0.43.
- **Reaches default path**: no (`rf_preprocessing` retired path; position-dependent
  mismatch model, off by default). Effect <= 0.43 kcal/mol.
- **Remedy**: test `x == reverse_complement(x)` for the perfect duplex. **Panels**: no.

### T8 (P3) Citation and registry inaccuracies in the Tm model

- `dS += 0.368 N ln[Na+]` is attributed to Owczarzy et al. (2004) Eq. 22
  (`thermodynamics.py:473-477,519`, registry `salt_correction_sodium`, SCIENCE_CITATIONS).
  The 0.368 entropy correction is SantaLucia (1998) PNAS; Owczarzy 2004's recommended
  function is the GC-dependent 1/Tm quadratic in ln[Na+] (FROM MEMORY).
- Initiation 0.2/-5.7 and terminal-AT 2.2/6.9 are SantaLucia & Hicks (2004), not
  SantaLucia (1998) Table 1 as SCIENCE_CITATIONS says; 1998 uses initiation with terminal
  G.C 0.1/-2.8 and A.T 2.3/4.1 (both VERIFIED against Biopython's `DNA_NN3`/`DNA_NN4`
  encodings, not the papers). The stacks are the 1998 set, which differs from 2004 only in
  AA/TT (-7.9/-22.2 vs -7.6/-21.3). The mix is numerically inconsequential (< 0.1 e.u.
  per terminal pair; < 0.1 C per AA step) but the stated provenance is inaccurate.
- `DELTA_G_MISMATCH` and registry `mismatch_duplex_delta_g` cite "SantaLucia (1998)";
  the mismatch values are Allawi & SantaLucia (1997, 1998a-c) and Peyret et al. (1999),
  compiled in SantaLucia & Hicks (2004).
- Registry `salt_correction_magnesium` units (see T1), and its note "The code applies
  total, not free" is half stale: `free_magnesium_mm` subtracts `dntp_conc` when set, but
  the default `dntp_conc` is 0, so the default still applies total Mg2+.
- `calculate_salt_correction` docstring cites SantaLucia 1998 for `12.5 log10[Na+]`
  (non-default `additive` method); I do not recall that form in SantaLucia 1998.
- `thermodynamic_filter.calculate_adaptive_dimer_threshold` docstring gives -7.5 for GC
  0.35 (code returns -7.71); `three_prime_stability.calculate_gc_deviation(0.35)` docstring
  gives -0.18 (code returns -0.15).
- **Reaches default path**: documentation only. **Remedy**: correct the citations; the
  registry is what `resolve_design_request` checks, so its provenance should be accurate.

### T9 (P3) 3' stability scoring

- **Where**: `three_prime_stability.py:152-200, 312-323, 207-217`.
- **Code assumes**: a 5-mer terminal dG "typical range -5 to -15 kcal/mol", scoring
  1.0 in [-12, -8]; terminal Tm by the Wallace rule; terminal A rejected under
  `moderate`/`strict`; module docstring claims "15-20% improvement in extension
  efficiency" and that 3' stability "affects 15-20% of experimental outcomes".
- **Evidence** (`misc.py`): over all 1,024 5-mers, `calculate_free_energy(.., 30 C)`
  ranges -7.59 to -1.37 kcal/mol; 0% fall in [-12, -8]. The conventional end-stability
  metric is the stacking dG of the 3'-terminal pentamer (Rychlik et al. 1990; Primer3
  default limit 9 kcal/mol; FROM MEMORY), which this function does not compute (it adds
  initiation). No source in the repository supports the terminal-A rule or the
  efficacy percentages for phi29.
- **Reaches default path**: no; `--enable-qa` (`pipeline_qa_integration.apply_post_step2_qa_filter`
  removes failing primers) and `analyze-stability`.
- **Remedy**: recalibrate or remove the energy bins; label terminal-A and percentages as
  unsupported. **Panels**: only with `--enable-qa`.

### T10 (P3) Hairpin search range and hairpin Tm

- **Where**: `secondary_structure.py:379` (`range(min_stem, n - min_stem - min_loop)`),
  `:399-401`.
- **Evidence** (`misc.py`): GCGTTTCGC (9-mer, 3-bp stem, 3-nt loop) returns no hairpin;
  the 10-mer analogue returns one. Hairpin `tm` comes from `energy_to_tm`, which assumes a
  bimolecular C/4 term and a 37 C reference while the energy was computed at the reaction
  temperature; it gave -21.96 C for a structure scored -4.55 kcal/mol.
- **Reaches default path**: no. **Remedy**: inclusive upper bound; unimolecular Tm =
  dH/dS for hairpins. **Panels**: equiphi29/bst Stage 0 only, for 9-mers (outside their
  10-18 nt range), so in practice no.

### T11 (P3) `calculate_binding_probability`

- **Where**: `thermodynamics.py:576-602`. P = 1/(1+exp(dG/RT)) with the 1 M standard-state
  dG and no concentration term. Evidence: 0.9999999992 for ACGTCAGTGA at 30 C, 0.963 for
  ATATAT. Reached only by `advanced_features._thermodynamic_features` (RF enhanced path,
  retired from default). Remedy: use theta = KC/(1+KC) as `occupancy.site_occupancy` does,
  or remove. Panels: no.

### T12 (P3) Dead or frozen code

- `calculate_tm_batch` and the deprecated `calculate_tm_batch_with_additives` (with the
  knowingly wrong additive coefficients, Known Issue entry #20 of the skill) have no
  callers in `neoswga/`.
- `melting_temp.temp` uses total Mg2+ (`f_mg = m_mg`) in the Owczarzy-2008 terms after
  computing free Mg2+ for the ratio only, in addition to the documented GC-fraction bug;
  frozen for the RF model, reachable only through `--amp-model`/`primer_attributes`.
- `network_optimizer._get_primer_tm` falls back to the melt shim (10 mM Na, 20 mM Mg,
  5 uM, GC bug) when no conditions are attached; `unified_optimizer` attaches them, so
  this is reachable only from direct construction.
- Remedy: delete the unused batch functions; leave the shim until the RF model is retired.

### T13 (P3) Default buffer species

- **Where**: `parameter.py:564,588-590`. Default `na_conc` 50 mM Na+, `nh4_conc` 0,
  `dntp_conc` 0, while Mg2+ and DTT default to the phi29 buffer.
- **Reference**: the commercial phi29 buffer is Tris-HCl, 10 mM MgCl2, 10 mM (NH4)2SO4,
  4 mM DTT, with no sodium (FROM MEMORY; the code's own comment at
  `reaction_conditions.py:311-317` says the same). MDA reactions contain dNTPs (about
  1-2 mM total, FROM MEMORY).
- **Evidence**: with Mg2+ at 10 mM the equivalence is dominated by Mg2+ (0.33 of 0.38 M),
  so the Na+ choice moves Tm little; 1.6 mM dNTP lowers free Mg2+ to 8.4 mM and a 12-mer
  Tm by about 0.4 C (hand calculation from the code's formula).
- **Reaches default path**: yes, small. **Remedy**: document the default as an
  approximation, or default to 20 mM NH4+ and a nominal dNTP. **Panels**: marginal.

## 3. Re-verification of prior open items in this area

From the swga-chemistry skill's known-issues list (outside the repository) and the in-repo records:

| Item | Status now | Evidence |
|---|---|---|
| #7 AG/TC NN parameter wrong | Fixed | `AG/TC` = -7.8/-21.0 = CT/GA; all 16 lookups match Biopython `DNA_NN3` (`bio_tables.py`) |
| "SantaLucia 1998 ten stacks correct" (defended) | Still correct | exact match to `DNA_NN3`; independent dH/dS match on 10 sequences |
| #20 five copies of additive coefficients: the `thermodynamics.py` copy | Still present, now dead | `calculate_tm_batch_with_additives` has no caller (T12). Other copies belong to the additives reviewer |
| Registry: Mg2+ equivalence applied to total, not free | Changed | free Mg2+ is used when `dntp_conc` is set; default `dntp_conc` = 0, so default is still total (T8, T13) |
| Dimer stability floor "decides nothing at the defaults"; temperature-aware only | Still holds | most negative dG of any run <= 3 bp is -2.83 kcal/mol at 30 C (`misc.py`), so a floor at or below that cannot fire with `max_dimer_bp` 3; dG has no salt term |
| `compute_free_energy_for_two_strings` early stop and no rotation | Still present, documented | only `rf_preprocessing` uses it; `mismatch_model` walks its own duplex |
| Items #10-#19 | Not in this area | polymerase registry, additives and mechanistic model; not re-checked here |

## 4. Verified correct

- **NN stacks**: all ten SantaLucia (1998) unified stacks and the six reverse-complement
  keys equal Biopython 1.88 `DNA_NN3` exactly (VERIFIED against Biopython's encoding,
  not the paper). Lookup orientation is right: the bottom strand is the complement read
  3'->5', so `AG/TC` resolves to `CT/GA`.
- **Initiation / terminal AT / symmetry**: 0.2/-5.7, 2.2/6.9, -1.4 equal SantaLucia &
  Hicks (2004) as encoded in Biopython `DNA_NN4` (VERIFIED against Biopython). Units:
  dH kcal/mol, dS cal/(mol K), converted with /1000 consistently.
- **dG(T)**: `calculate_free_energy`, `secondary_structure` and `occupancy` use
  dG = dH - T dS with T in kelvin. `max_dimer_dg` is evaluated at the reaction
  temperature (`lazy_dimer.dimer_screen(temp=...)` -> `is_dimer_thermodynamic(temperature=...)`).
- **Mismatch NN table**: the 16 Watson-Crick dG37 values in `DELTA_G_MISMATCH` match
  SantaLucia (1998) (FROM MEMORY); the 48 mismatch doublets match dG37 derived from
  Biopython `DNA_IMM1` (Allawi & SantaLucia; Peyret) within 0.06 kcal/mol, the residual
  being published dG37 against dH - T dS rounding (`bio_tables.py`). Initiation 0.98/1.03
  and symmetry 0.43 match SantaLucia 1998 (FROM MEMORY).
- **mismatch_model**: rotation `y[::-1]/x[::-1]` is the correct 180-degree rotation;
  orientation `x = primer`, `y = complement(neighbour)` is correct; dTm = Tm ddG/dH is the
  correct first-order perturbation of Tm = dH/(dS + R ln C) (with ddG at Tm approximated by
  ddG at 37 C, as documented); terminal positions are excluded from the internal table.
- **Occupancy**: theta = 1/(1+exp((dH/R)(1/T - 1/Tm))) is the exact two-state
  bimolecular occupancy at fixed free-primer concentration, given the Tm's own
  concentration term (see T2 for which term that should be).
- **Dimer screen**: `is_dimer_fast` finds the longest common substring of a and
  revcomp(b), which is antiparallel contiguous complementarity; trigger at
  `max_dimer_bp + 1`; `dimer_validation_issue` is inclusive-allowed, consistent with it.
  Dense matrix, lazy screen and `max_complementary_run` gave 0 disagreements on a
  600-primer mixed-length (6-12 nt) pool for `max_dimer_bp` 2-7 (`misc.py`). A configured
  `max_dimer_dg` forces the pairwise branch. The screen has no 3'-end weighting; it is
  position-blind and therefore conservative, which is the swga convention.
- **mismatch_counts**: canonical counts sum both strands, matching the binding sites of a
  primer on double-stranded DNA; class-disjointness walk is correct.
- **Owczarzy 2008 regime threshold** 0.22 in `melting_temp.py` matches the paper's
  abstract (VERIFIED via PubMed); my Owczarzy-2008 implementation matched Biopython
  `saltcorr=7` within 0.2 C.
- **Primer concentration default** 0.5 uM per oligo is plausible for a 6-10-primer panel at
  a several-uM total (published SWGA totals of a few uM, FROM MEMORY); the per-oligo value
  reaches the Tm (`ReactionConditions.primer_conc`).
- `adjust_tm` with no additives is the identity (26.852 C both ways for ATCGATGC).

## 5. Not determined

- Whether Owczarzy 2008 or the code's equivalence predicts 6-12-mer Tm better at 10 mM
  Mg2+ and 30 C. Owczarzy 2008's duplexes were, as I recall, 15-30 bp, so both are
  extrapolations here. Settled by UV melting of a few 8-12-mers in phi29 buffer, or by a
  published short-oligo Mg2+ melting set.
- The origin of the coefficient 3.3; a literature search beyond the Owczarzy abstract was
  not done.
- The correct mismatch penalty for phi29 at 30 C, and whether the T1/T2 understatement of
  occupancy and the T3 understatement of mismatch cost cancel in delivered panels. Settled
  by re-running the D3 / wMel-*Drosophila* design with each change separately and
  comparing panels and the outcome ranking of the 2026-10-02 record.
- DNA hairpin loop values (T4) and the SantaLucia 1998 attribution of 0.368 (T8) are from
  memory; checking SantaLucia & Hicks (2004) Table 4 and SantaLucia (1998) Eq. 7 would
  settle them.
- Published SWGA per-primer concentrations (T2 context) were not re-read.
