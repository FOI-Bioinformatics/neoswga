# Chemistry assumptions and optimisations: audit of 2026-12-29

Audited at `14fb415` (main, clean). Four read-only reviews, one per area, each
checked the code against primary sources where it could and turned claims into
small runs where it could. The area reports, the shared brief and every script
behind a figure are in
[2026-12-29-chemistry-and-optimisation-audit/](2026-12-29-chemistry-and-optimisation-audit/):

| Area | Report | Prefix | Scripts |
|---|---|---|---|
| Thermodynamics (NN parameters, Tm, salt, mismatch, dimers, secondary structure) | `thermodynamics.md` | T | `scripts/t_work/` |
| Reaction conditions, additives, polymerase registry, presets | `reaction-conditions.md` | C | `scripts/c_probe/` |
| Binding, selectivity, coverage reach, filter thresholds, simulators | `binding-and-simulation.md` | B | `scripts/B/` |
| Optimisers and performance optimisations | `optimisation.md` | O | `scripts/opt/` |

The 2026-09-21 record (`chemistry_model_evidence.md`) says the primary literature
was not re-read when the evidence registry was compiled. This audit re-read
abstracts, and full text where PubMed Central had it, for the constants it
quotes. Each area report marks every literature figure as either verified in
this session or quoted from memory. The memory-only figures are listed in each
report's section 5.

## Size of the claims

All the default-path effects below were measured on random k-mers, synthetic
inputs, or for O1 the prepared wMel shortlist. No full design was re-run under
any proposed fix. Where a finding says that a fix "changes the gate verdict for
N% of k-mers", that is a statement about the filter's decision on random
sequence, not about delivered panels. Whether several of these effects cancel in
a delivered panel is not determined; section 4 lists the runs that would settle
it.

## 1. Findings that reach the default design path

Severity follows the brief: P1 changes a delivered panel or a figure a user acts
on in the default path (`count-kmers -> filter -> prepare-candidates -> optimize`,
`hybrid`, phi29 at 30 C).

| ID | Sev | Finding | Status of evidence |
|---|---|---|---|
| O1 | P1 | `hybrid` Stage 2 (`_network_refine`) never decrements its bin-coverage counter. The lookup uses `self._bin_key(b)` (`hybrid_optimizer.py:922`), while the decrement uses the region object `b` (`:945-948`), so the decrement creates and deletes a key the counter does not hold. The "bins only this primer covers" axis is stale after the first removal. | Confirmed by reading the code and on a synthetic case. On the wMel shortlist the corrected counter delivers a different panel at n = 6, 12 and 24 (Jaccard 0.66-0.71); coverage changes by -0.004, -0.002 and +0.016. One pair, no host. |
| B1 | P1 | Step 2 judges each candidate only in the counter's stored canonical orientation. The 3' rules in `filter_extra` (no three G/C at the 3' end; a GC clamp in the last five bases) depend on orientation, but the reverse complement binds the same sites with the same Tm and GC. | Confirmed by reading the code (`pipeline.py:1294`; `kmer_backend` counts canonically). On random k-mers about 19% of site sets fail only because of the stored orientation, and about 19% pass only because of it. Delivered 3' ends lean towards A and C. Effect on delivered panels not measured. |
| T1 | P1 | The Mg2+ salt term is the sodium-equivalence `[Na+] + 3.3*sqrt([Mg2+])` (molar units), attributed in the code, the registry and `SCIENCE_CITATIONS.md` to Owczarzy et al. (2008). That paper fits an empirical Mg2+ correction function and does not use an equivalence (abstract verified). No source for 3.3 was found. `_calculate_tm_entropy_salt` also uses total rather than free Mg2+. | Confirmed by reading the code (`thermodynamics.py:441-447`, `:524-529`). At phi29 defaults the computed Tm is 1.0-3.2 C below Owczarzy 2008 for 8-12-mers (4.9 C for 6-mers), checked against Biopython and an independent implementation. The 20-50 C Tm gate changes its verdict for 4.8-11.2% of random k-mers. Both models are extrapolations to 6-12-mers. |
| B2 | P1, provisional | The Stage-2 amplification network (`network_optimizer.build_edges`, `:316-326`) joins any two opposite-strand sites within reach, including divergent pairs that face away from each other. | Confirmed by reading the code. Not measured on delivered panels. |
| B3 | P2 | The filter's Gini gate scores a strand with no sites as 0.0, the best value (`utility.gini_exact([]) == 0`), and averages it in. A strand with n gaps cannot exceed (n-1)/n, so with three or fewer gaps `max_gini` 0.7 cannot reject anything. In linear mode the end gaps are ignored. `background_evenness` already handles the empty strand correctly. | Confirmed: `gini_exact([]) = 0`, `gini_exact([1, 999]) = 0.499`, `gini_exact([1, 1, 999]) = 0.665`. |
| T3 / B5 | P2 | The uniform `mismatch_penalty` of 4.0 C is 3-5 times smaller than the shift the codebase's own nearest-neighbour mismatch table gives for an internal single mismatch: medians of 18.5, 15.1 and 12.6 C for 8-, 10- and 12-mers. For a 12-mer at 30 C, a one-mismatch host site is weighted 0.96 rather than about 0.71. The registry's "4-8 C" uncertainty has no source. | Measured with the repository's own table, which its 2026-10-02 record calls not independently verified. |
| T2 / B9 | P2 | Tm and occupancy use the equal-strand concentration term (C/2). In SWGA the primer is in large excess over template sites, where the term approaches C. | Code reading and arithmetic. Combined with T1, the gate verdict differs for 10.6-18.4% of random k-mers. |
| C6 / T13 | P2 | The default buffer is 50 mM Na+, with no NH4+ and no dNTP. It is not the phi29 buffer the defaults otherwise follow. With the NEB phi29 salts plus 4 mM total dNTP, Tm falls by 1.2-1.6 C, the opposite direction to T1 and T2. | Measured on random k-mers: the gate verdict flips for 7% of 12-mers and 2% of 10-mers. |
| O3 | P2 | The default post-selection swap refinement spends its 10,000-evaluation budget pair by pair in pool order, counted across rounds. With 2,000 candidates and 12 primers it only ever examines about the first 833 candidates and makes at most one swap. | Demonstrated on a synthetic case. Consistent with the recorded "finds one swap". |
| O2 | P2 | `optimize` widens the inventory frontier, up to four doublings, whenever a panel comes out short (`optimization_service.py:553-582`). The 2026-09-19 record decided `optimize` would not refill. | Demonstrated with stubs. It did not fire in any of the 45 recorded runs. |
| O8 | P3 | The CLI path always attaches a pool objective, so the Stage-1 floor compares effective coverage rather than the raw binned coverage that the docstring and CLAUDE.md describe. | Documentation only. |

The Tm gate itself sits on choices with no recorded source. These include the
phi29 window of 20-50 C (swga's historic default was 15-45 C, quoted from
memory), the salt term (T1), the concentration term (T2) and the buffer (C6).
The four corrections do not all move Tm in the same direction, so they should be
decided and measured together.

## 2. Findings on other paths

Ordered by how directly a user acts on the output.

| ID | Sev | Finding | Path |
|---|---|---|---|
| T5 | P2 | The thermodynamic screen substitutes 0.0 for failed homodimer, hairpin and heterodimer evaluations, which breaks the unknown-is-not-zero rule. The Stage-0 cache returns every candidate when none passed. | `equiphi29`/`bst` Stage 0, multi-genome |
| T4 | P2 | Secondary-structure energies are roughly doubled: each stack is scored as a whole 4-mer duplex and hairpin stems are counted twice. A perfect 10-mer duplex scores -25.8 against -12.7 kcal/mol. The energies also ignore salt and use non-DNA loop penalties. 37 of 400 random 12-15-mers fail the hairpin limit at 42 C, against 0 of 400 with DNA values. | `equiphi29`/`bst` Stage 0, `--enable-qa`, `analyze-dimers` |
| C1 / C2 | P2 | The mechanistic model scores binding with a Gaussian centred at reaction temperature + 7 C and applies it twice, so a primer 20 C more stable than the reaction scores about 0.001. That contradicts the occupancy model. `interpret` prints "Expected enrichment: N-fold" from an uncalibrated product that grows linearly with primer count. | `suggest`, `optimize-conditions`, `interpret`, `simulate` |
| C3 | P2 | `optimize-conditions` without primers recommends 1.5-2.5 mM Mg2+ (pinned by tests), then crashes in `json.dump` and leaves a truncated JSON file. | `optimize-conditions` |
| C4, C5 | P2 | `suggest` picks Mg2+ by the Tm Gaussian rather than by enzyme (bst3.0 gets 15 mM). `max_primer_length` ignores the polymerase, so a 20-nt Bst primer is reported as exceeding a 14-bp safe maximum. | `suggest` |
| C7, C8 | P2 | Four live copies of the additive Tm model still disagree (prior item 20). DMSO at -0.55 C/% is 27% below von Ahsen et al.'s fitted 0.75 C/% (prior item 19). | only when additives are set |
| C12 | P2 | The kon clamp at 0.1 hides the SSB, PEG and kon boosts for 12-mers at 30 C (prior item 17). | mechanistic model |
| O4 | P2 | The ensemble winner is chosen by `panel_rank` (shortfall, effective coverage, host sites), not by `normalized_score`, so `--application` does not change it. CLAUDE.md says otherwise. | `ensemble` |
| O5 | P2 | `clique` enumeration is not reproducible across processes once `max_cliques` binds, because candidates are visited in string-hash order. | `clique` |
| B4 | P2 | The strand-alternation ("convergent gap") metric counts divergent pairs and ignores same-strand runs. | reported only |
| B6, B7 | P2 | The `predict-efficiency` enrichment formula and its "95% CI" have no source. `genome_analysis` counts N in the GC denominator and recommends PCR-range Mg2+ and k values outside the phi29 range. | auxiliary commands |
| B8 | P2 | The simulator kinetic constants have no source. Two citations in `replication_simulator` point to unrelated papers ("Paez 2004 PNAS 101:6261" is a Drosophila paper; "Kool 1998 ARBBS 27:1" is a haemoglobin review; both checked on PubMed). | `simulate` |
| T6-T12, B10-B14, C9-C11, C13-C21, O6, O7, O9, O10 | P3 | Citation and registry inaccuracies, dead code, an off-by-one in the hairpin search (9-mers skipped), a self-complementary Tm term, stale reach docstrings, DTT defaults, smaller unknown-as-zero cases in reporting helpers, the `gc_adaptive_strategy` private table (167 nt/s, prior item 12). | see the area reports |

## 3. Prior open items (swga-chemistry skill, 2026-08)

| # | Item | Now |
|---|---|---|
| 10 | Polymerase does not reach every step | Fixed (presets and `optimize --polymerase` reach Tm, k and Mg) |
| 11 | GC-adaptive path swaps the enzyme and keeps phi29 windows | Fixed (`retune_for_polymerase`, k clamped to the registry) |
| 12 | `gc_adaptive_strategy` private polymerase table | Still open (C15, B14); reaches only a printed recommendation |
| 13 | `suggest` cannot describe four enzymes | Changed: no KeyError, but C4 and C5 |
| 14 | Several meanings of coverage compared against 0.95 | Changed, partly open (O6: four thresholds on three quantities) |
| 15 | Selection reach and reporting reach | Partly fixed |
| 16 | `propanediol_m` half-wired | Partly fixed (C14) |
| 17 | `Pathway.TM` no-op; kon clamp | TM interaction now fires, with the opposite sign to its description (C13); clamp unchanged (C12) |
| 18 | `show-presets` covers four presets | Fixed |
| 19 | DMSO coefficient | Still open (C8) |
| 20 | Copies of the additive coefficients | Still open (C7) |

## 4. What was found correct

- All ten SantaLucia (1998) unified nearest-neighbour stacks, the 48 mismatch
  doublets the code carries, and the base-pair dimer screen. The dense-matrix
  and pairwise dimer screens agreed on every pair tested.
- The isostabilising concentrations of betaine (5.2 M, Rees et al. 1993) and
  TMAC (3 M, Melchior and von Hippel 1973); formamide at -0.65 C/% falls within
  Blake and Delcourt (1996) and Hutton (1977). All three abstracts were verified.
  All three are long-DNA measurements, so their registry status should read
  `estimated`.
- The KI-8 fix that made network reach polymerase-specific is in place.
- `prefetch_pool_counts` never answers 0 for an unfetched form, and the swap
  acceptance keeps the incumbent and never trades a feasible panel for an
  infeasible one.

## 5. Not determined, and what would settle it

- Whether O1, B1, B2, B3 and the Tm-model set (T1, T2, C6) change delivered
  panels, and in which direction. Settle by applying each fix separately in a
  scratch checkout, then re-running `filter` and `optimize` on the prepared
  `examples/wolbachia_pool_design/work` and on D3 at n = 6, 12 and 24, one run
  at a time. Compare effective coverage, density and the panel.
- Whether Owczarzy 2008 or the current equivalence predicts 6-12-mer Tm better
  at 10 mM Mg2+ and 30 C. Both are extrapolations. Only short-oligo melting data
  in phi29 buffer would settle it.
- The correct single-mismatch penalty for short primers at 30 C. The
  repository's 10-19 C figure rests on a mismatch table that has not been
  independently verified.
- The phi29 Tm window (20-50 C), the source of phi29's 53 nt/s (the Blanco 1989
  abstract states no rate), EquiPhi29 and Bst processivities, and the vendor
  buffer compositions. These need the full papers or the vendor manuals.
- How often O2 fires at large requested sizes, and whether O3's prefix
  truncation changes panels. Settle with a size sweep counting
  `frontier_refills`, and by re-running with `swap_max_evaluations` raised to
  pool size x n x 3.

## 6. Suggested order of work

1. **O1.** A one-line keying fix with a regression test. It changes delivered
   panels, so the change needs the measurement above and a record.
   Fixed 2026-12-29:
   [2026-12-29-stage2-prices-coverage-on-current-counts.md](2026-12-29-stage2-prices-coverage-on-current-counts.md).
2. **B1.** Evaluate both orientations of each canonical k-mer and deliver the
   one that passes, or decide deliberately to keep one orientation. This changes
   shortlists.
   Fixed 2026-12-31:
   [2026-12-31-a-binding-site-set-is-judged-in-both-orientations.md](2026-12-31-a-binding-site-set-is-judged-in-both-orientations.md).
3. **B3, T5.** Unknown-as-best and unknown-as-zero, under the project's own
   rules.
4. **The Tm model as one decision (T1, T2, C6, T13, and the phi29 window).**
   Measure the four together, because they move Tm in opposite directions.
5. **T3 mismatch penalty, B2 network edges, O2, O3.** Each needs a measurement
   before a decision. O2 contradicts a recorded decision, so it is either
   reverted or the record is updated.
6. **The non-default chemistry fixes and citation corrections** (C1-C5, T4,
   B6-B8, C7, C8, C10, T8). These do not touch the default path; the citation
   fixes are documentation only.
