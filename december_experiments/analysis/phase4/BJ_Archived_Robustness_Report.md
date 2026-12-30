# Archived robustness map — exploratory Phase 4 preparation (23 Dec 2026)

This reanalysis used all 14 000 original replicate outputs in 50 configured scenarios at H=30. It is not the five-family E2 gate, and does not include the held-out shift or the new full experiments. Per scenario, paired differences were computed on the same replicate. A directional claim was tagged "holds" when the mean signed difference exceeded twice its MCSE, "reverses" when below minus twice its MCSE, and otherwise "within 2 MCSE". This describes simulation precision, not clinical significance, independent-test uncertainty, formal hypothesis testing, or equivalence. Monitoring cells failing both mean burden bands were separately marked not assessed. No outcome-driven deletion.

| Exploratory claim | Holds | Reverses | Within 2 MCSE | Not assessed |
|---|---:|---:|---:|---:|
| Positive LR apparent AUROC optimism |50|0|0|0|
| Positive LightGBM apparent AUROC optimism |50|0|0|0|
| CV reduces mean absolute AUROC error vs apparent: LR |48|0|2|0|
| CV reduces mean absolute AUROC error vs apparent: LightGBM |50|0|0|0|
| Pooled CV AUROC coverage below 95%: LR |46|0|4|0|
| Pooled CV AUROC coverage below 95%: LightGBM |50|0|0|0|
| Calendar exceeds LR reference AUROC |44|6|0|0|
| Calendar exceeds LR reference AP |16|31|3|0|
| Calendar exceeds LightGBM reference AUROC |45|5|0|0|
| Calendar exceeds LightGBM reference AP |37|11|2|0|
| CUSUM exceeds LR reference sensitivity (native) |11|4|1|34|
| CUSUM exceeds hybrid reference sensitivity (native) |11|4|1|34|
| CUSUM exceeds LightGBM reference sensitivity (native) |12|3|0|35|

Monitoring gate uses archived mean false-alarm rate per patient-year (CUSUM 0.49–0.51 and comparison 0.45–0.58), not total alarm burden; calibration targeted total episodes, and native episode counts differ. This is a stricter screening exercise, not an exactly matched-burden comparison. Reports a mean test-burden compatibility screen and does not establish per-replicate matching. Do not interpret the not-assessed cells as reversals or passes. Both false alarm and total burden must be made explicit in the final estimands.

## Implications for the rewrite (not approved manuscript prose)
Lead with the error of internal validation rather than ranking classifiers. Apparent optimism and the error reduction with patient-block CV are much more consistent in the archived scenario grid than method superiority. Undercoverage remains a limitation; coverage is conditional on defined intervals and measured against a finite independent simulated reference. The calendar comparison is conditional on timing distribution and performance metric; do not recommend calendar-only over learned models universally. The monitoring comparison is conditional on the episode rule and burden compatibility, and must include negative controls and alternate monitors. E5 full and E6 pilot indicate a paired CI may abstain or mislead, and higher event count does not imply a universal performance threshold.

Files: archived_robustness_cells.csv (650 cell rows), archived_robustness_by_family.csv, archived_robustness_overview.csv, build_archived_robustness.py. Exclude the final held-out E2 shift until recommendations are frozen with authors.

## Candidate recommendation ladder for author discussion
1. Count independent event patients, not landmark rows; do not use an arbitrary event minimum as proof of adequacy.
2. Preserve patient-level separation and retune every learned step within validation samples.
3. Report apparent performance only as an optimism diagnostic; prioritise out-of-fold or independent estimates.
4. Report uncertainty and coverage failures, not only mean performance; avoid claiming interval validity by choice of validation label.
5. Report AUROC alongside average precision and prevalence-relative lift; include a calendar/time baseline.
6. For monitoring, predefine episode rules, target and realised alarm burden, window and exposure; avoid superiority if matched-burden evidence is absent.
7. Report onset- and diagnosis-referenced lead separately; pre-onset alarms are prognostic, not episode detection.
8. Compare methods on paired patient-level predictions with an abstention option; do not treat a non-significant difference as equivalence or claim universal benefit. E5/E6 estimates remain conditional on design.

These are provisional methodological recommendations, not an approved 4-of-5 robustness gate. Final E2 evidence and author review are still required. Do not test a shifted scenario during wording development.
