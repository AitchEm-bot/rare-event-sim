# Biometrical Journal revision changelog

## 2026-12-22 — Phase 1 intake and reproducibility audit

- Preserved the previous Renal Failure LaTeX source, bibliography, figures and style files as the local version-control baseline. The exact latest Overleaf edits are not independently verified.
- Reviewed the director's `fix.md` and the supplied archive. Identified that the code implements the lab digital-twin benchmark, not the rare-event simulation reported in the manuscript.
- Ran the lab's existing manifest checker without running training or generating new scientific results. It reported 216 passed checks, 0 failed checks, 13 regeneration skips, 27 derived entries, 8 command entries and 13 untraceable entries (277 total).
- Checked current Wiley Biometrical Journal author instructions and AI disclosure guidance.
- Recorded outstanding code and provenance requirements in the companion phase 1 audit.
- No scientific claims, numbers, citations or analysis specifications have been changed; no new simulations have run.
- AI assistance: ChatGPT inspected the files, ran the manifest checker, reviewed the journal instructions and prepared this audit. Author review and confirmation are still required.
- Open: exact manuscript simulation repository, saved replicate outputs, analysis plan/parameter register/decision log, environment, runtime and final manuscript source confirmation. Phase 1 acceptance tests are not complete.

## 2026-12-22 — Correct repository and Phase 1 verification
- Acquired new archive, identified earlier ZIP as outdated branch. Verified all 23,000 main/review filenames against configs.
- Installed matching direct pins and clean Python 3.11.9 environment; ran tests, rebuilt historical reports, checked manuscript table rows, verified 2,750 stored repetitions and reran five original seed replicates.
- Bitwise independent replay did not match; recorded differences without replacing results. Confirmed Table 5 percentages and approximate positive landmark counts.
- Added report-only stale replicate-count correction and regression test. No analysis method changed, no new analysis run.
- Prepared draft reviewer instructions, table-to-script map, initial ledger and check scripts. Remaining strict reproduction, all-scenario reduced run, full prose ledger and author sign-off unresolved.
- ChatGPT assisted with code execution, audit scripts, report correction and documentation. Authors still need to review the outputs and approve methodological decisions.

## 2026-12-22 — Phase 1 follow-up
- Diagnosed a calendar-score near-tie discrepancy; no production scoring change.
- Ran the one-replicate main grid and two review scenarios in isolated paths; produced reduced reports, verified 93 tests and the review output guard.
- Added review runner and report path options; documented replay limitations and steps.
- Traced grouped manuscript claims; proposed wording corrections without modifying LaTeX or archived results.
- Open: exact replay, full 10-replicate reduced workflow, complete number manifest, author approval and choice of scientific path.
- ChatGPT assisted with these checks, code patches and drafting.

## 2026-12-22 — E5 pilot
- Implemented isolated shared-partition paired patient-level bootstrap analysis per fix.md.
- Five new E5 tests, complete original suite + new tests (98 passed).
- Pilot: 70 replicates, 1,120 comparison rows. All intervals defined.
- Found important detector threshold-transfer instability and unequal realised alarm burdens. Diagnostic only; no scoring or threshold rules changed after pilot. No full E5 or E6 run launched.
- Added dated protocol, implementation note and pilot report. Proposed a separately specified calibration sensitivity analysis before scaling.
- AI assistance: ChatGPT drafted code and plan, ran checks and interpreted engineering pilot. Author review required.

## 2026-12-22 — E5 calibration sensitivity and full-run authorisation
- Prespecified fitted-model calibration versus original pooled OOF thresholds as additional post hoc comparison.
- Ran 140 replicates, 3,360 records; all original 840 monitoring rows reproduced within numerical tolerance. 100 tests passed; additional full composition test passed.
- Improved mean detector alarm-burden agreement, but strict joint gate still fails in multiple pilot conditions. Both protocols retained.
- Alghala approved 500 replicates per scenario, 3,500 total. Dated specification and resumable full-run script prepared and execution initiated. No full-run conclusions yet.
- ChatGPT drafted code, ran checks, documented and interpreted pilot observations; no edits to archived results or LaTeX.
