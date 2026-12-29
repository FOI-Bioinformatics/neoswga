# Shared brief: neoswga chemistry-assumption and optimisation audit (2026-12-29)

Repo: the repository root (main at 14fb415, clean). NeoSWGA selects primer
sets for selective whole-genome amplification (SWGA): short primers (6-12 nt, longer for
EquiPhi29/Bst) in isothermal strand-displacement reactions (phi29 at 30 C by default).
Read CLAUDE.md first: it is the working summary and lists
the rules a change must keep.

## Rules for you

- READ-ONLY on the repository. Do not edit, create or delete any file under the repo,
  do not run git checkout/stash/commit, do not run the test suite. Write only to your own
  output file in .
- Small Python checks are encouraged to turn a claim into evidence. Use
  `~/miniforge3/envs/neoswga313/bin/python` (neoswga is installed editable). Run scripts from
  the scratchpad directory, never write into the repo. NO genome-scale runs, no `neoswga
  design/filter/optimize` on real genomes, nothing that uses more than ~1 GB of RAM: this
  18 GB machine has crashed from memory exhaustion. Another agent may be running at the same
  time.
- Earlier records exist. Before reporting something, check whether it is already recorded and
  whether it has been fixed since: docs/validation/ (115 records; in particular
  chemistry_model_evidence.md, optimization_audit_2026-09-19.md,
  2026-12-16-functionality-and-performance-audit.md, additives_coverage_audit_2026-09-14,
  dimer_stability_floor_2026-09-18.md, 2026-10-02-position-dependent-mismatch.md),
  docs/SCIENCE_CITATIONS.md, docs/LIMITATIONS.md, docs/development/KNOWN_ISSUES.md,
  neoswga/core/registry/INCONSISTENCIES.md, neoswga/core/registry/model_evidence.json.
  A prior skill file listed these as OPEN in 2026-08 and they may now be fixed; re-verify
  any that fall in your area against the CURRENT code:
  the swga-chemistry skill file references/known-issues.md (outside the repository)
  (items 10-20). Report each one as still-open / fixed / changed, with evidence.
- chemistry_model_evidence.md states that the primary literature was NOT re-read when the
  registry was compiled. Re-checking constants against primary sources is the point of this
  audit. You may use web search / PubMed tools if available. For every literature value you
  quote, give the source (authors, year, journal, table/equation if known) and say whether you
  verified it in this session or are quoting from memory. Never present a from-memory figure
  as verified.
- Use modest scientific language. State the size of a claim. Distinguish "wrong" (contradicts
  a source or its own docs), "unsupported" (no source; empirical), "extrapolated" (source
  covers a different domain, e.g. 37 C, long duplexes) and "correct".
- For each finding, determine whether it reaches the DEFAULT design path
  (count-kmers -> filter -> prepare-candidates -> optimize with hybrid, phi29 30 C) or only a
  non-default / reporting / auxiliary path. Trace the call path; a constant nothing reads is a
  different finding from one that decides selection.

## Output file format (markdown)

1. Scope: files read.
2. Findings table, then one section per finding:
   ID (your prefix + number), severity, title, file:line, what the code assumes, the reference
   value and source (verified/from-memory), evidence (command + output where you ran one),
   reaches default path? (yes/no, with the call path), suggested remedy, and whether it changes
   delivered panels if fixed.
   Severity: P1 = wrong value or logic that changes a delivered panel or a figure a user acts
   on in the default path; P2 = wrong on a non-default path, or a reported figure that is
   misleading; P3 = documentation, dead code, minor inconsistency.
3. Re-verification of prior open items in your area (still open / fixed / changed).
4. Verified correct: constants and logic you checked and found right, with source.
5. Not determined: what you could not settle and what would settle it.

Return to the caller only: the output path, counts by severity, and the three most important
findings in one line each.
