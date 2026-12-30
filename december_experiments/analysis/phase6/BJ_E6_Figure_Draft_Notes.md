# E6 decision and monitoring figure candidates (23 Dec 2026)
 
`plot_e6_decisions.py` produces separate core and no-creatinine-signal plots using the fixed 10% event proportion. Full mode refuses to run without the complete 1,500-file E6 grid, success marker and validated full summary. E5 K20 (500 repetitions) is the anchor; E6 K40, 80, 160 have 250 each. Only the CV, full-reference results are shown; monitoring comparisons use the common run episode rule and study window. A pilot-only, explicitly labelled rendering tests layout and data selection; it is not submission evidence.
 
- A/B: correct directional decisive interval proportion among nonzero reference contrasts, including inconclusive assessments as non-successes; exact 95% binomial intervals for simulation uncertainty. Dashed 0.80 is the specified descriptive benchmark, not a universal event threshold.
- C: conditional reference-interval coverage, with exact binomial confidence intervals for the simulated coverage rate and nominal 0.95 reference. Coverage concerns finite independent synthetic reference performance, not truth in patients.
- D: mean realised total episodes per patient-year in the independent reference, with the pre-existing separate detector/CUSUM mean bands. CUSUM is only drawn once after checking equality between the two detector calibration protocols. Mean matching cannot imply per-replicate matching or clinical utility.
 
The full figure sources remain separate from pilot data; the script exports the exact rows plotted. Full mode awaits E6 completion and scientific review. New-only 200-replicate sensitivity analysis remains part of the full report, not represented as independent confirmation.
