# B. Reaction conditions, additives, polymerase data -- audit (prefix C)

Auditor: subagent, 2026-12-29, repo main at 14fb415. Read-only; probes run from
`c_probe/` (p1-p7.py) with
`~/miniforge3/envs/neoswga313/bin/python`.

Literature checks: abstracts (and one PMC full text) were read in this session through
PubMed. "Verified" below means the figure was read in that abstract/full text today.
"From memory" means it was not read today and must not be cited as checked.

## 1. Scope: files read

`neoswga/core/`: reaction_conditions.py, additives.py, additive_interactions.py,
additive_optimizer.py, mechanistic_params.py, mechanistic_model.py, registry/polymerases.py,
registry/views.py, registry/model_evidence.json, registry/INCONSISTENCIES.md,
model_evidence.py (parts), condition_suggester.py, gc_adaptive_strategy.py, wizard.py (parts),
parameter.py (defaults, get_params chemistry block, retune, preset overlay), condition_sweep.py,
pipeline.py (`_apply_gc_adaptive_defaults`, `_apply_adaptive_additives`),
results_interpreter.py (enrichment estimate), set_size_optimizer.py (auto-size use of
mechanistic effects), stochastic_simulator.py (processivity_step), thermodynamics.py
(deprecated additive copy only).
`neoswga/cli/`: _common.py (presets, `validate_effective_chemistry`), analysis.py
(show-presets, optimize-conditions), commands.py (`run_suggest`), pipeline.py (auto-size).
Tests consulted: test_model_evidence_contract.py, test_magnesium_recommendations_are_isothermal.py,
test_reaction_conditions.py (Mg section).
Records consulted: docs/validation/chemistry_model_evidence.md, INCONSISTENCIES.md,
the swga-chemistry skill's known-issues list (outside the repository), items 10-20.

Default design path, as traced: `get_params` -> phi29, 30 C, na_conc 50 mM, mg_conc 10 mM,
nh4/k/dntp 0, dtt 4 mM, primer_conc 0.5 uM, no additives, Tm window 20-50 C, k 6-12
(probe p7). `ReactionConditions.calculate_effective_tm` -> `adjust_tm` ->
`AdditiveConcentrations` Arrhenius path. With no additive set, the additive correction is 0,
so additive coefficients do not reach the default path; the buffer does. `MechanisticModel`
is not on the default selection path (`mechanistic_weight` defaults to 0.0).

## 2. Findings

| ID | Sev | Title | Default path? |
|---|---|---|---|
| C1 | P2 | Mechanistic "binding probability" falls for stable primers; contradicts the occupancy model | no (suggest, optimize-conditions sweep, interpret, simulate) |
| C2 | P2 | `interpret` prints "Expected enrichment: N-fold" from an uncalibrated product | downstream report of default runs |
| C3 | P2 | `optimize-conditions` (no primers) recommends 1.5-2.5 mM Mg and then crashes, leaving a truncated JSON | no |
| C4 | P2 | `suggest` magnesium is chosen by the Tm Gaussian, not by enzyme requirement (bst3.0 -> 15 mM) | no |
| C5 | P2 | `max_primer_length` is polymerase-blind: a 20-nt Bst primer "exceeds safe maximum 14 bp" | no |
| C6 | P2 | Default buffer is not the phi29 buffer the code cites (Na 50, no NH4+, no dNTP) | yes (Tm gate) |
| C7 | P2 | Four live copies of the additive Tm model still disagree (item 20) | canonical copy only, inert at defaults |
| C8 | P2 | DMSO -0.55 C/% sits 27% below von Ahsen's fitted 0.75 C/% (item 19) | only when DMSO set |
| C9 | P3 | Trehalose -3.0 C/M below the one verified figure (3.5-7.5 C/M) | only when set |
| C10 | P3 | Evidence registry statuses and values contradict the code and the sources | no gating effect |
| C11 | P3 | Betaine uniform -1.2 C/M unsupported; a docstring still claims Rees measured it | only when set |
| C12 | P2 | kon clamp at 0.1 hides SSB, PEG and kon boosts for 12-mers at 30 C (item 17) | no |
| C13 | P3 | Pathway.TM interaction now fires, with the opposite sign to its description | no |
| C14 | P3 | propanediol still half-wired (item 16) | only when set |
| C15 | P3 | gc_adaptive_strategy is still a private polymerase table (item 12) | no (needs genome_gc) |
| C16 | P3 | Registry: several enzyme figures unsourced, mis-attributed or internally inconsistent | network reach for non-phi29; simulation |
| C17 | P3 | DTT defaults disagree with the buffers cited (bst, bsu, equiphi29) | no |
| C18 | P3 | Arrhenius scaling of equilibrium Tm shifts has no basis; small | only when additives set |
| C19 | P3 | `suggest` phi29 path prints "Confidence: 95%" and calls betaine "primer stability" | no |
| C20 | P3 | Most mechanistic constants are empirical and unlabelled; interaction references carry no such numbers | no |
| C21 | P3 | Stale citations and comments | no |

Counts: P1 0, P2 9, P3 12.

---

### C1 (P2) Mechanistic binding term treats a stable primer as a non-binding one

- File: `neoswga/core/mechanistic_model.py:580-677` (`_calculate_kinetics`, `_tm_to_binding_prob`);
  constants `mechanistic_params.py` kinetics `optimal_delta_t: 7.0`, `delta_t_width: 5.0`.
- Assumes: binding probability = Gaussian in (Tm - T) centred at +7 C, width 5 C. The same
  Gaussian is applied a second time as `kon_factor`, and `effective_binding = base_binding *
  accessibility * kon_factor`, so the term enters squared. A primer whose Tm is 20 C above the
  reaction scores about 0.001.
- Reference: a two-state duplex is more fully bound the further Tm lies above the reaction
  temperature; there is no penalty for stability in an equilibrium binding model (standard
  thermodynamics). The project's own occupancy model says the same:
  `chemistry_model_evidence.md` reports occupancy 0.99999 for phi29 30 C. The two models in
  one codebase predict opposite things for the same primer. No source is given for the
  Gaussian (constants unlabelled).
- Evidence (p1.py): phi29 30 C, no additives, `ATGCATGCATGC` (eff. Tm 51.3 C):
  `kon=0.100 bind=0.002 amp=0.001`. Adding 1 M propanediol lowers Tm 5.3 C and raises
  `amp` to 0.034 (34x) -- the model rewards Tm depression for any primer above T+7.
  p6.py: over the condition-sweep grid, mean amplification for random 8-mers is highest at
  28 C/0% DMSO (0.151) and lowest at 38 C/7.5% (0.0001); for 10-12-mers it peaks at
  30-35 C. The shape is set by where each primer's Tm falls relative to T+7, not by enzyme
  behaviour.
- Reaches default path: no. Consumers: `AdditiveOptimizer` score (`suggest` for every enzyme
  except phi29, and `suggest --use-optimizer`), `condition_sweep` amplification axis
  (`optimize-conditions --primers --bg`), `results_interpreter` (C2), `stochastic_simulator`
  kon, `--auto-size` (its effect there is clamped away: p-probe gave 12 primers for every k
  and enzyme because `recommend_set_size` clamps to the profile's `typical_size`), and the
  `network` method only when `mechanistic_weight > 0`.
- Remedy: replace the Gaussian with the occupancy the project already computes
  (`occupancy.py`), or remove the binding term from the amplification product and say the
  model scores enzyme effects only. Do not apply it twice.
- Changes delivered panels if fixed: no on default; changes `suggest`, sweep rankings and
  `interpret` figures.

### C2 (P2) `interpret` reports an "Expected enrichment" with no calibration

- File: `neoswga/core/results_interpreter.py:620-667`, printed at `:773-779`.
- Assumes: fold enrichment = mean mechanistic amplification factor x number of primers x
  `processivity_bonus(polymerase)`, clamped to [1, 10000]. No background term.
- Reference: the project states elsewhere that model metrics are not fold enrichment
  (`pool_planner.py:498`, `pool_plan_report.py:448`); `quality_thresholds.py` records that
  measured enrichment in the benchmark ranges 13x-120x and is not predicted by such terms.
- Evidence: `processivity_bonus` = 11.77 (phi29), 11.97 (equiphi29), 6.64 (bst), 1.0
  (klenow). With the C1 factor of ~0.36 for random 12-mers (p6), six primers print about
  25-fold and twelve primers about 51-fold, identical whether the host binds them or not.
  Output line: `Expected enrichment: {N}-fold ... (Based on mechanistic model prediction)`.
- Reaches default path: it is printed by `neoswga interpret` on a default run's output.
- Remedy: remove the figure, or rename it and state that it is not a prediction of
  enrichment; it cannot be read against any measurement.
- Changes panels: no; removes a misleading user-facing number.

### C3 (P2) `optimize-conditions` without primers: PCR magnesium, then a crash

- Files: `neoswga/core/reaction_conditions.py:889-924` (`optimize_mg_concentration` returns
  2.5 / 2.0 / 1.5 mM), `:1443-1520` (`recommend_conditions` puts a `ReactionConditions`
  object in the dict), `neoswga/cli/analysis.py:121-153`.
- Assumes: Mg 1.5-2.5 mM; the docstring still says "Balanced genomes: Standard 2.0 mM".
- Reference: phi29-family buffers 10 mM MgCl2 (NEB phi29 buffer; from memory), which the
  registry, presets and mechanistic model use; 1.5-2.5 mM is below the model's own
  `mg_low_threshold` (4.0). The 2026 repair (`test_magnesium_recommendations_are_isothermal.py`)
  covered `suggest` and `AdditiveOptimizer` and missed this third recommender;
  `tests/test_reaction_conditions.py:220-256` pins the PCR values.
- Evidence: `neoswga optimize-conditions --fg neoswga/core/smoke/pcDNA.fasta -o ./oc_out`
  printed the recommendation, then `ERROR: Invalid input: Object of type ReactionConditions
  is not JSON serializable`, leaving `oc_out/recommended_conditions.json` truncated after
  `"conditions":` with `"mg_conc": 2.0` in it (340 bytes, invalid JSON). p2.py:
  `recommend_conditions` gives 2.5 / 2.0 / 1.5 mM at 25 / 50 / 70% GC.
- Reaches default path: no (`optimize-conditions` without `--primers/--bg`).
- Remedy: route through `condition_suggester.suggested_mg_conc` (buffer value with a GC delta),
  drop the object from the dict (or serialise `to_dict()`), write atomically. Update the
  pinned tests.
- Changes panels: no.

### C4 (P2) `suggest` chooses magnesium to tune Tm, not for the enzyme

- File: `neoswga/core/additive_optimizer.py:230-345, 437-523`.
- Assumes: the Mg grid 4-15 mM is searched against `predicted_amplification_factor`. The enzyme
  Mg term is flat across 4-15 mM, so the only Mg dependence left is Mg -> Tm -> C1 Gaussian.
- Evidence (probe): bst3.0 20-mer, 68 C, score 0.049/0.130/0.174/0.280 at Mg 4/8/10/15 mM,
  tracking Tm 66.3 -> 69.4 C; recommended Mg 15 mM. `neoswga suggest --genome-gc 0.5
  --polymerase X` recommended Mg 12 mM (bst), 15 mM (bst3.0), 8 mM (bsu, klenow), against
  buffer values 8, 8, 10, 10.
- Reference: LAMP/Bst buffers run near 8 mM total Mg (2 mM in buffer + 6 mM added; from
  memory). 15 mM for Bst 3.0 is an artefact.
- Reaches default path: no.
- Remedy: hold Mg at `default_mg_conc` unless a Mg-specific enzyme model exists; at least
  report it as the buffer value, not an optimisation result.
- Changes panels: no.

### C5 (P2) Safe-length heuristic ignores the polymerase

- File: `neoswga/core/reaction_conditions.py:672-786` (`max_primer_length`), called by
  `additive_optimizer.py:466`.
- Assumes: base maximum 12 nt for every enzyme, +1 only for equiphi29.
- Reference: the registry gives bst/bst3.0 15-25 nt, and `require_model_support` REFUSES a Bst
  design below 15 nt. The heuristic and the refusal cannot both be satisfied.
- Evidence: `neoswga suggest --genome-gc 0.5 --polymerase bst` -> "Primer length 20bp exceeds
  safe maximum (14bp)"; bst3.0 -> "(12bp)".
- Reaches default path: no.
- Remedy: start from `primer_length_ranges()[polymerase][1]`, or skip the check outside the
  phi29 family.
- Changes panels: no.

### C6 (P2) The default buffer does not describe the phi29 reaction the code cites

- Files: `neoswga/core/parameter.py:564-595` (na_conc 50.0, k/nh4/dntp 0.0),
  `reaction_conditions.py:240-334`; the comments at `parameter.py:13-16` and
  `reaction_conditions.py:313-318` state the phi29 buffer is 10 mM (NH4)2SO4 with no sodium.
- Assumes: 50 mM Na+, no NH4+, total Mg free (no dNTP).
- Reference: NEB phi29 buffer 50 mM Tris-HCl, 10 mM MgCl2, 10 mM (NH4)2SO4, 4 mM DTT (from
  memory; consistent with the code's own comments). von Ahsen et al. 2001, Clin Chem
  47:1956 (verified abstract) correct the Mg term with (Mg2+ - dNTP), i.e. dNTPs chelate Mg
  about 1:1. SWGA protocols add dNTPs at mM level (exact figure not checked here).
- Evidence (p5.py, 600 random 8/10/12-mers, phi29 30 C): dNTP 1.6 mM total: Tm -0.33 C mean;
  dNTP 4 mM: -0.96 C; NEB salts (Na 0, NH4+ 20 mM) plus dNTP 4 mM: -1.41 C (range -1.22 to
  -1.64). Against the default 20-50 C window, Tm-gate status changes for 7% of 12-mers and 2%
  of 10-mers (34% of random 12-mers lie above 50 C at defaults).
- Reaches default path: yes. Call path: `get_params` -> `build_reaction_conditions` ->
  `ReactionConditions.calculate_effective_tm` -> `thermo.calculate_tm_with_salt` (filter Tm
  gate, occupancy, effective coverage).
- Remedy: either make the defaults the cited buffer (nh4_conc 20, na_conc 0, a stated dNTP
  default) or state in the schema/docs that the default salt is a convention and not the
  phi29 buffer. Either changes the Tm the gate reads.
- Changes delivered panels if fixed: probably for 12-mer designs (shortlist moves at the
  50 C edge); not measured. Rated P2 rather than P1 because no panel change was shown and
  the 20-50 C window itself has no recorded source (C16 / section 5).

### C7 (P2) The additive Tm model exists in four live copies that disagree (item 20)

- Files: canonical `additives.py:102-300` (ArrheniusTmCorrector over
  `mechanistic_params.ADDITIVE_TM_PARAMS`); `additives.py:463-479` fixed path;
  `reaction_conditions.py:431-459` (`use_arrhenius=False`); `mechanistic_model.py:228-298`;
  plus the deprecated `thermodynamics.py:1117-1121` (DMSO 0.6, betaine 2.3).
- Evidence (p4.py, `GCGATGCGTCGC`, GC 0.75, 30 C; columns canonical / RC-fixed /
  AdditiveConcentrations-fixed / mechanistic):
  - DMSO 5%: -2.689 / -2.750 / -2.750 / -3.969
  - urea 1 M: -2.831 / -2.500 / -2.500 / -3.719 (GC preference only on the canonical path)
  - propanediol 1 M: -5.304 / **0.000** / -5.400 / -1.219 (RC fixed path omits it;
    mechanistic path omits it)
  - every mechanistic value carries a -1.219 C offset at ZERO additive for this primer
    (-2.438 for `GCGCGGCCGCGC`, p1.py): its betaine/TMAC sigmoids are not anchored at 0 --
    the defect `additives.py:650-660` records as fixed in that copy only.
- Reaches default path: the canonical copy, which returns 0 with no additive. The
  mechanistic copy reaches `MechanisticEffects.tm_correction` (reported) and the Pathway.TM
  delta (C13).
- Remedy: one function; make the others call it; delete the sigmoid copy. A test asserting
  the copies agree at several (additive, GC, length) points.
- Changes panels: no at defaults; yes for runs with additives only if the canonical copy
  changes.

### C8 (P2) DMSO coefficient (item 19)

- Files: `mechanistic_params.py:49-58` (`ref_coef -0.55`), copies at `additives.py:524`,
  `reaction_conditions.py:435`, `mechanistic_params.py:172`.
- Reference: von Ahsen, Wittwer & Schuetz 2001, Clin Chem 47:1956, doi:10.1093/clinchem/47.11.1956
  (PMID 11673362): DMSO term 0.75 C per % in a nearest-neighbour model, fitted to 475 duplexes
  in PCR buffer -- **verified (abstract)**. Chester & Marshak 1993, Anal Biochem 209:284,
  doi:10.1006/abio.1993.1121: the abstract gives no coefficient -- verified that the abstract
  has none; full text not read. Varadaraj & Skinner 1994, Gene 140:1,
  doi:10.1016/0378-1119(94)90723-4: a PCR specificity study, reports no Tm coefficient --
  verified (abstract). The repository attributes two different ranges to Chester & Marshak
  (`model_evidence.json`: "0.6-0.75"; `additives.py:519`: "-0.5 to -0.6"); neither could be
  checked.
- Evidence: at 30 C the canonical path gives -0.538 C/% (Arrhenius factor 0.978); at 5% DMSO
  that is 2.7 C against 3.75 C from von Ahsen, a 1.0 C difference.
- Reaches default path: no; reaches every run that sets DMSO (presets enhanced_equiphi29,
  high_gc_genome, long_primers_15mer, gc_melt, low_temp, klenow, extreme_gc; GC-adaptive at
  GC > 70%).
- Remedy: adopt 0.75 (the one verified, oligo-scale fit) or record -0.55 as a chosen value
  with von Ahsen as the reference it departs from. Both domains are PCR-length primers at
  PCR temperatures, so status "estimated" either way.
- Changes panels: yes for DMSO runs (Tm gate and occupancy move by ~0.2 C per %).

### C9 (P3) Trehalose coefficient below the one checked figure

- File: `mechanistic_params.py:88-102` (`-3.0` C/M).
- Reference: Horakova et al. 2011, BMC Biotechnol 11:41, doi:10.1186/1472-6750-11-41, full text
  (PMC3102612) **verified**: 0.2 M trehalose lowered Tm of a 22-mer duplex (45.5% GC, qPCR mix
  with intercalating dye) by 0.7-1.5 C, i.e. 3.5-7.5 C/M if linear. Spiess et al. 2004, Clin
  Chem 50:1256: no abstract available, not checked.
- Reaches: gc_melt preset (0.5 M), suggest ADDITIVE_MATRIX for GC-rich.
- Remedy: record it as below the only checked data point, or move toward ~5 C/M with the
  single-concentration caveat. Not a priority.

### C10 (P3) The evidence registry misstates several records

- File: `neoswga/core/registry/model_evidence.json`.
- `tm_urea`: status `measured`, source Lesnick & Bhalla (1995), note "Selected over Hutton
  (1977) -5 C/M". Hutton 1977, NAR 4:3537, doi:10.1093/nar/4.10.3537 reports **-2.25 C/M over
  0-8 M** (verified abstract); `mechanistic_params.py:104-120` already says so. A PubMed citation
  lookup for NAR 1995 23:4665 returned no article (verified absence of a match); the code
  comment says the paper could not be located. By the registry's own definition this is not
  `measured`.
- `tm_formamide`: `measured`, but the sources are long DNA at melting temperatures (Blake &
  Delcourt 1996: 11 plasmid domains; Hutton 1977: bacterial DNA), applied to 6-12-mers at 30 C
  -- the registry's definition of `estimated`. `mechanistic_params` calls it "extrapolated".
- `tm_ethanol`: `estimated` with source Cheng 1994; `mechanistic_params` says `unsupported`
  with empty source, and `additives.py:585-588` says Cheng reports no ethanol coefficient.
- `tm_propanediol`: value `-5.3`, status `empirical`, no source; code has `-5.4`, status
  `measured`, source Horakova 2011. The verified figure (4.9-5.9 C at 1 M, 22-mer, one
  concentration, qPCR buffer with dye) supports `estimated`. The note also says it is absent
  from the range validator, which is no longer true for `AdditiveConcentrations` (C14).
- `tm_betaine_uniform`: cites Henke 1997, whose abstract (verified,
  doi:10.1093/nar/25.19.3957) reports no Tm figure.
- `test_the_registry_agrees_with_the_shipped_constants` checks 3 quantities, none an additive,
  which is how these drifted.
- Effect: statuses do not gate (only `absent` refuses), so no run changes. Remedy: correct the
  five records and parametrise the agreement test over every `tm_*` record with a value.

### C11 (P3) Betaine uniform term unsupported

- Files: `mechanistic_params.py:59-77`, `additives.py:526-538`.
- The -1.2 C/M uniform term is stated in the code as "a chosen midpoint, not a measurement";
  the `_betaine_uniform_correction` docstring still says "Rees et al. (1993) measured -1.0 to
  -1.5C/M at 37C". Rees 1993 (verified abstract, doi:10.1021/bi00052a019) gives the 5.2 M
  isostabilising point and no uniform coefficient. Remedy: correct the docstring.

### C12 (P2) kon clamp hides SSB, PEG and the kon boosts (item 17, still open)

- File: `mechanistic_model.py:650` (`max(0.1, min(3.0, kon_factor))`).
- Evidence (p1.py): phi29 30 C, `ATGCATGCATGC`: kon 0.100 with no additive, with SSB, with 5%
  PEG; amplification 0.001 in all three. SSB's x2 multiplier and PEG's crowding gain are
  invisible for the primer lengths this project designs, because the C1 Gaussian already puts
  them under the floor.
- Reaches default path: no (suggest, sweep, simulate, interpret; `low_temp` and other SSB
  configurations show no SSB effect).
- Remedy: fixing C1 removes most of the cause; otherwise apply multipliers after the clamp.

### C13 (P3) Pathway.TM interaction: fires now, wrong sign and wrong basis

- Files: `mechanistic_model.py:160-172`, `additive_interactions.py:427-441`.
- Changed since item 17: `interaction_delta` now reaches the effective Tm.
- Evidence: betaine 1 M + DMSO 5%, `GCGCGGCCGCGC`: modifier 1.0 at template GC 0.5, 1.03 at
  0.6; effective Tm 62.946 -> 62.682 C (-0.26 C). The registered description is "Combined
  effect reduces Tm depression for high-GC primers"; the delta increases it. It is keyed on
  TEMPLATE GC, not primer GC, and scaled from the mechanistic sigmoid correction (-9.035 C)
  rather than the canonical one (-6.178 C). The 0.02 coefficient has no source (reference
  "Henke 1997", whose abstract has no Tm data).
- Remedy: delete the interaction, or define it on primer GC with a sign that matches its text.

### C14 (P3) propanediol still half-wired (item 16)

- Now present: schema key, `ReactionConditions` field and `to_dict`, canonical Tm path,
  `AdditiveConcentrations` range check (0-1.5 M).
- Still missing: `ReactionConditions._validate` (probe: `ReactionConditions(propanediol_m=5.0)`
  constructs; the first Tm call raises `ValueError ... outside valid range [0, 1.5]`),
  `AdditiveConcentrations.to_dict` (`additives.py:868-881`), the `use_arrhenius=False` path,
  the mechanistic Tm path, the interaction map, any CLI flag.

### C15 (P3) gc_adaptive_strategy is still a private polymerase table (item 12, still open)

- File: `gc_adaptive_strategy.py:197-243`: phi29 `extension_rate=167.0` (registry 53),
  `kmer_range=(8, 12)` (registry 6-12), `min_primer_tm=25.0` (registry 20), GC 0.30-0.70
  (registry 0.25-0.75); equiphi29 k 11-15 (registry 10-18), `max_extension=80000`. Imports
  nothing from the registry.
- Reach: `pipeline._apply_gc_adaptive_defaults` clamps k into the registry range and uses
  `retune_for_polymerase`, so the pipeline no longer inherits the table's Tm/temperature
  (item 11 fixed). The wizard uses the table's polymerase choice and k range; `multi-genome`
  prints "Extension rate: 167 bp/s". `_select_polymerase` switches a balanced (35-65% GC)
  genome to equiphi29 when `genome_gc` is set and `polymerase` is not ("slightly better
  overall", no source).
- Also: `_apply_gc_adaptive_defaults` catches every `Exception` and logs a warning
  (`pipeline.py:693-694`), so a failure after `retune_for_polymerase` leaves a half-applied
  configuration -- the "unknown is not success" rule.
- Remedy: derive the table's enzyme figures from the registry; keep only the GC deltas; let
  the exception propagate.

### C16 (P3) Polymerase registry figures

`neoswga/core/registry/polymerases.py`:
- bst `optimal_temp=63.0`, `temp_optimal_range=(60, 65)`; the bst3.0 comment in the same file
  says "Bst 2.0's 65 C optimum", and NEB documents 65 C for Bst 2.0 (from memory). Internal
  contradiction either way.
- equiphi29 `temp_optimal_range=(42, 45)`; the project's own chemistry skill records Thermo
  MAN0030288 as 30-45 C with 42 C optimal (not re-read today). `processivity` "~80 kb (NEB)"
  in `reaction_conditions.py:57`: EquiPhi29 is a Thermo product; 80 kb has no source.
  `extension_rate_nt_s=200` has no source (phi29 is 53).
- phi29 `temp_optimal_range=(30, 40)` is described as "vendor-recommended" in the dataclass;
  vendors specify 30 C (from memory) and phi29 loses activity at 37-40 C.
- bst/bst3.0 `processivity_bp=2000`, `extension_rate_nt_s=100`, `error_rate=1e-4`: no source.
  `processivity_bp` reaches `max_extension` (network reach) for bst runs.
- klenow and bsu `processivity_step=0.99005` = exp(-100/10000), i.e. 10 kb, against
  `processivity_bp` 40 and 50. Read only by `stochastic_simulator` when
  `use_mechanistic_model=False` (otherwise recomputed, `stochastic_simulator.py:228`).
- klenow `references=("Bambara et al. (1978) JBC 253:413",)`, the paper INCONSISTENCIES #4 says
  does not support its processivity; description "moderate processivity" against
  `distributive=True`.
- phi29 53 nt/s attributed to Blanco 1989: the Blanco abstract (verified,
  PMID 2498321) states >70 kb and strand displacement and gives no rate; the 53 nt/s figure
  may be in the full text (not read).
- Reach: simulation and reporting, plus bst network reach. Remedy: source or mark each as
  `assumed` in `model_evidence.json`; fix the bst optimum contradiction.

### C17 (P3) DTT defaults

- File: `parameter.py:33-40`. bst and bst3.0 4 mM: NEB Isothermal Amplification Buffer
  contains no DTT (from memory). bsu 4 mM: the registry's own "SOURCED" buffer comment
  (`polymerases.py:327-328`) says 1 mM DTT. equiphi29 4 mM: Thermo recommends 1 mM DTT (from
  memory). The comment at `parameter.py:26-28` and `mechanistic_params.py:236` attributes a
  (NH4)2SO4 + 4 mM DTT buffer to Thermo MAN0030290; that composition is NEB's (the Thermo phi29
  buffer is acetate-based, from memory).
- Effect: `MechanisticModel` penalises DTT below `default_dtt_mm`; a user entering the bsu
  vendor value (1 mM) loses 15% stability. No Tm effect.

### C18 (P3) Arrhenius scaling of additive Tm shifts

- File: `additives.py:102-212`, `mechanistic_params.py` `activation_energy` 1000-3000 J/mol,
  "estimated from Chester 1993 / Rees 1993 multi-temp data".
- An equilibrium Tm shift is not a rate; no source fits an activation energy to it, and the
  Chester & Marshak abstract describes no multi-temperature Tm-shift measurement.
- Size: DMSO -0.538 / -0.559 / -0.593 C per % at 30 / 42 / 63 C (probe), i.e. -2.2% to +7.8%
  around the 37 C value. The docstring example ("-2.9C" for 5% at 42 C) gives -2.79.
- Remedy: drop the factor (use the 37 C value with an `estimated` status) or label it empirical.

### C19 (P3) `suggest` phi29 output

- `condition_suggester.py:435-451, 497`: prints "Confidence: 95%" from a base of 0.85 with
  fixed increments; the AdditiveOptimizer path labels its band "not a measured confidence",
  this one does not. Rationale text "Betaine: 1.0M (primer stability)" for a balanced genome:
  betaine lowers duplex Tm. Primer range 8-12 vs registry 6-12. Remedy: label as heuristic;
  fix the wording.

### C20 (P3) Unlabelled empirical constants in the mechanistic model

- Marked EMPIRICAL: BSA, DTT, PEG, betaine peak. Unmarked and unsourced: `optimal_delta_t`,
  `delta_t_width`, all kon/koff boosts, `ssb_kon_multiplier 2.0`, `formamide_coef 0.06`,
  glycerol terms, `temp_activity_coef 0.03`, the structure pathway, per-enzyme
  `dmso_response` and `additive_limits`, all interaction coefficients. The interaction
  references (Vasilescu 2008, Sarkar 1990, Musso 2006, Varadharajan 2017, Ralser 2006) are
  PCR-enhancer studies that, as far as recalled (not checked today), report no such
  coefficients. The DMSO-Mg "chelation" term has no chemical source and only fires below
  3 mM Mg, so it is dead at every default.
- Presented as measured? `AdditiveOptimizer` labels its score heuristic; `interpret` prints
  "(Based on mechanistic model prediction)" beside an N-fold figure (C2); the condition
  summary prints "PREDICTED EFFECTS". Remedy: mark each `empirical` in place and in
  `model_evidence.json`.

### C21 (P3) Stale citations and comments

- `reaction_conditions.py:1-37` header: Spiess 2004 "Biotechniques 36:732-736" (corrected
  elsewhere to Clin Chem 50:1256), Cheng 1994 for ethanol, "Klenow exo- (37C, moderate
  processivity)", "Bst 2.0/3.0 (60-65C)".
- `additive_optimizer.py:246-249`, `registry/views.py:100-101`, `polymerases.py:107-109`:
  "bst (60.0 vs 63.0)" -- collapsed to 63 by INCONSISTENCIES #3.
- `additives.py:546-552` trehalose docstring still cites Biotechniques and "2-4 C/M".
- `reaction_conditions.py:1426-1434` (`optimize_conditions_for_primers`) comments give
  betaine -2.3 C/M and DMSO -0.6 C/% beside the shipped -1.2/-0.55.
- TMAC at 0.01-0.1 M is modelled as a small Tm depressant and not as a counterion; at low
  concentration TMA+ screens phosphate like Na+ (from memory). Negligible under 10 mM Mg2+.

## 3. Re-verification of prior open items (skill known-issues 10-20)

| # | Status | Evidence |
|---|---|---|
| 10 polymerase does not reach everything | **fixed** | p7.py: with the `bst` preset overlay, `get_params` gives 63 C, Tm 50-75, k 15-25, Mg 8; klenow 37 C, Tm 20-55, k 8-15, DTT 1; equiphi29 42 C, Tm 37-62, k 10-18. `optimize --polymerase` precedence at `cli/pipeline.py:750` (code reading only). |
| 11 GC-adaptive swaps enzyme, leaves windows | **fixed** | `pipeline.py:600-660` uses `retune_for_polymerase` and clamps k into the registry range (code reading). Residual: blanket `except Exception` (C15). |
| 12 gc_adaptive_strategy private table | **still open** | C15: 167 nt/s, 8-12, Tm 25, GC 0.30-0.70, no registry import. |
| 13 suggest cannot describe four enzymes | **changed** | No KeyError; bst/bst3.0/bsu/klenow route to AdditiveOptimizer and print a recommendation. New defects in that output: C4 (Mg), C5 (length). ConditionSuggester and the wizard menu still cover only phi29/equiphi29; the wizard now writes the registry temperature. |
| 14, 15 coverage meanings / reach | not checked (outside this area) | |
| 16 propanediol half-wired | **partly fixed** | C14. |
| 17 Pathway.TM no-op; kon clamp | **changed / still open** | TM interaction now fires but with the wrong sign and basis (C13); kon clamp unchanged (C12). |
| 18 show-presets covers four of eleven | **fixed** | `cli/analysis.py:23-38` loops over all `PRESET_NAMES` through `load_preset_conditions`, the function `--preset` uses (p3.py tabulates all eleven). `_build_presets` still covers `PRESET_NAMES[:4]` but is not what `show-presets` prints. |
| 19 DMSO coefficient | **still open** | C8; additionally the range attributed to Chester & Marshak is itself unverifiable from the abstract and stated two ways in the repo. |
| 20 five copies of the coefficients | **still open** | C7: four live copies plus the deprecated one, measured to disagree. |

## 4. Verified correct

- Formamide -0.65 C/%: Blake & Delcourt 1996, NAR 24:2095, doi:10.1093/nar/24.11.2095, report
  2.4-2.9 C per mole formamide (verified abstract); with 1% v/v = 0.251 M (density 1.13 g/mL,
  MW 45.04; from memory) that is 0.60-0.73 C/%. Hutton 1977 reports 0.60 C/% for 0.035-0.88 M
  NaCl (verified abstract). -0.65 is inside both; domain is long DNA (status should be
  `estimated`, C10).
- Betaine isostabilising concentration 5.2 M: Rees et al. 1993, Biochemistry 32:137,
  doi:10.1021/bi00052a019 (verified abstract).
- TMAC isostabilising concentration 3 M: Melchior & von Hippel 1973, PNAS 70:298,
  doi:10.1073/pnas.70.2.298 (verified abstract; 2.4 M for tetraethylammonium).
- Urea -2.5 C/M is within 11% of Hutton's -2.25 C/M over 0-8 M on long DNA (verified abstract);
  the source attribution is what is wrong (C10).
- Propanediol -5.4 C/M equals the midpoint of Horakova et al. 2011's 4.9-5.9 C at 1 M
  (verified full text, PMC3102612), for one 22-mer at one concentration.
- phi29 processivity >70 kb: Blanco et al. 1989, JBC 264:8935 (verified abstract).
- Betaine/TMAC composition `1-(1-b)(1-t)` bounds equalisation at 100% (code reading; correct
  as a composition rule).
- Mg defaults phi29/equiphi29 10 mM, bsu/klenow 10 mM (NEBuffer 2), bst 8 mM (LAMP practice):
  consistent with vendor buffers as recalled (from memory, not re-read).
- Glycerol refusal and preset glycerol drop; preset temperatures inside each enzyme's hard
  range; preset Mg all >= 8 mM (p3.py).
- `show-presets` and `--preset` read the same factory (p3.py, code).

## 5. Not determined

- Whether C6 changes a delivered panel: run filter + optimize on the prepared
  `examples/wolbachia_pool_design/work` with `nh4_conc: 20, na_conc: 0, dntp_conc: 4` against
  the default (12-mers; one run at a time on this machine).
- The DMSO coefficient in Chester & Marshak 1993 (full text not in PMC) and the trehalose figure
  in Spiess 2004 (no abstract): needs the papers.
- EquiPhi29 temperature range, processivity and DTT (Thermo MAN0030288); Bst 2.0 optimum and
  Isothermal Amplification Buffer composition (NEB): read the vendor documents.
- The source of the phi29 Tm window 20-50 C (`primer_tm_range`); swga's historic defaults were
  15-45 C (from memory; `get_current_config` falls back to 15/45). Not established which is
  right for 10 mM Mg2+ and 0.5 uM per oligo.
- Low-concentration TMAC sign (counterion vs destabiliser) for short oligos: needs a source.
- The default `primer_conc` of 0.5 uM per oligo against SWGA protocol totals; left to the
  Tm/salt reviewer.
