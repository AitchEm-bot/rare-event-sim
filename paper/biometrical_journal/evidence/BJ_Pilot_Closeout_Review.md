# Completed pilot review — 23 December 2026

Author-review evidence extract, not full-scale inference. Source CSVs remain unchanged. All calculations use only existing pilot records; no new model fits, scientific parameters, or held-out family access. This is a post hoc descriptive review.

## E1: reactive follow-up

The fitted pilot confirms a density ratio below one in all four reactive cells (director gate >1). Mean of replicate-specific density ratios differs from the generator-only aggregate ratio; both definitions are reported separately. Same mean median-lag statistic within each K; do not infer equality of every fitted event day from that alone (generator-only audit examined paired days).

| family | K | density_ratio_mean | density_ratio_mcse | median_diagnosis_lag_mean | n_retests_mean |
| --- | --- | --- | --- | --- | --- |
| reactive | 5 | 0.904 | 0.098 | 23.493 | 27.900 |
| sparse_triggered | 5 | 0.846 | 0.080 | 23.493 | 0.000 |
| reactive | 10 | 0.796 | 0.070 | 24.222 | 25.300 |
| sparse_triggered | 10 | 0.733 | 0.055 | 24.222 | 0.000 |
| reactive | 20 | 0.916 | 0.058 | 23.309 | 26.700 |
| sparse_triggered | 20 | 0.844 | 0.058 | 23.309 | 0.000 |
| reactive | 40 | 0.867 | 0.042 | 23.086 | 25.700 |
| sparse_triggered | 40 | 0.808 | 0.033 | 23.086 | 0.000 |

## E2: variant grid

All 24 conditions contain ten replicate bundles. Highest mean reference AUROC and AP differ in 16/24 conditions. Top means are descriptive rankings only. The sparse-triggered control is a sixth comparative family, not an additional vote in the five-variant recommendation criterion. No final recommendations frozen and no shifted-family test.

| family | K | AUROC_method | AUROC_mean | AP_method | AP_mean | AP_winner_lift |
| --- | --- | --- | --- | --- | --- | --- |
| base | 5 | calendar | 0.7095 | calendar | 0.0052 | 2.0782 |
| base | 10 | calendar | 0.7083 | hybrid | 0.0107 | 2.1412 |
| base | 20 | calendar | 0.7031 | lr | 0.0248 | 2.3584 |
| base | 40 | hybrid | 0.6898 | lr | 0.0537 | 2.4367 |
| noisy | 5 | calendar | 0.7095 | calendar | 0.0052 | 2.0782 |
| noisy | 10 | calendar | 0.7083 | calendar | 0.0104 | 2.0729 |
| noisy | 20 | calendar | 0.7031 | hybrid | 0.0257 | 2.4381 |
| noisy | 40 | hybrid | 0.6884 | hybrid | 0.0494 | 2.2397 |
| reactive | 5 | calendar | 0.6600 | lr | 0.0141 | 5.2760 |
| reactive | 10 | calendar | 0.7001 | lr | 0.0298 | 5.6704 |
| reactive | 20 | calendar | 0.6939 | lr | 0.0437 | 3.9474 |
| reactive | 40 | hybrid | 0.6787 | lr | 0.0947 | 4.0905 |
| short | 5 | calendar | 0.7095 | calendar | 0.0052 | 2.0782 |
| short | 10 | calendar | 0.7083 | calendar | 0.0104 | 2.0729 |
| short | 20 | calendar | 0.7031 | hybrid | 0.0214 | 2.0338 |
| short | 40 | calendar | 0.6858 | hybrid | 0.0430 | 1.9508 |
| sparse_triggered | 5 | calendar | 0.6598 | lr | 0.0112 | 4.1784 |
| sparse_triggered | 10 | calendar | 0.7001 | lr | 0.0264 | 5.0264 |
| sparse_triggered | 20 | calendar | 0.6939 | lr | 0.0391 | 3.5326 |
| sparse_triggered | 40 | hybrid | 0.6813 | lr | 0.0898 | 3.8783 |
| weak | 5 | calendar | 0.7095 | calendar | 0.0052 | 2.0782 |
| weak | 10 | calendar | 0.7083 | calendar | 0.0104 | 2.0729 |
| weak | 20 | calendar | 0.7031 | hybrid | 0.0220 | 2.0876 |
| weak | 40 | calendar | 0.6858 | hybrid | 0.0448 | 2.0321 |

See variant_monitor_review.csv for prodrome-locked monitoring at day 30 and consecutive-run episodes, including actual burden, sensitivity MCSE and conditional lead. Do not infer equal burden or ranking certainty.

## E4: fixed-grid pilot

40/40 completed. The fixed-calendar landmarks support identical risk sets across H within a scenario, rather than equivalence of metrics or all methods. The following LR CV AUROC contrasts are descriptive: estimate minus finite independent reference, with MCSE.

| K | horizon | n | mean_est | mean_true | bias | mcse_bias |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 14 | 10 | 0.626 | 0.647 | -0.021 | 0.047 |
| 5 | 30 | 10 | 0.584 | 0.627 | -0.043 | 0.043 |
| 5 | 60 | 10 | 0.605 | 0.615 | -0.011 | 0.034 |
| 10 | 14 | 10 | 0.608 | 0.673 | -0.065 | 0.032 |
| 10 | 30 | 10 | 0.581 | 0.640 | -0.058 | 0.033 |
| 10 | 60 | 10 | 0.611 | 0.627 | -0.015 | 0.034 |
| 20 | 14 | 10 | 0.696 | 0.682 | 0.014 | 0.021 |
| 20 | 30 | 10 | 0.668 | 0.664 | 0.004 | 0.023 |
| 20 | 60 | 10 | 0.658 | 0.663 | -0.005 | 0.019 |
| 40 | 14 | 10 | 0.690 | 0.699 | -0.009 | 0.016 |
| 40 | 30 | 10 | 0.668 | 0.668 | 0.000 | 0.017 |
| 40 | 60 | 10 | 0.670 | 0.662 | 0.008 | 0.016 |

## E8: start-day and lead-time pilot

start_sweep_review.csv retains all four start days, five monitoring methods, and four K values, common consecutive-run episode definition and study window. It preserves conditional lead, zero-inclusive lead, share of caught events alarmed before onset, and actual burden. No causal effect or absolute ceiling; refer to all-event oracle audit separately.

## Validation comparators

40 completed pilot replicates (10 per K), 120 method records; calendar NCV is a separate 40-replicate pilot. .632+ errors are closer to zero than .632 in every LR and original LightGBM mean cell, but small replicate count and 30 bootstrap draws preclude a general recommendation. Nested CV is patient-average Brier only, and no coverage gain is observed for LR; mean interval widths are greater.

| K | method | auc632_error_mean | auc632_error_mcse | auc632plus_error_mean | auc632plus_error_mcse | boot_defined_mean | ncv_covered_mean | naive_covered_mean | ncv_width_mean | naive_width_mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5 | lgbm | 0.124 | 0.022 | 0.023 | 0.032 | 26.800 | NA | NA | NA | NA |
| 5 | lr | 0.066 | 0.033 | 0.021 | 0.040 | 26.800 | 0.900 | 0.900 | 0.031 | 0.024 |
| 10 | lgbm | 0.127 | 0.011 | 0.026 | 0.022 | 29.900 | NA | NA | NA | NA |
| 10 | lr | 0.042 | 0.024 | 0.011 | 0.029 | 29.900 | 1.000 | 1.000 | 0.046 | 0.039 |
| 20 | lgbm | 0.113 | 0.014 | 0.057 | 0.020 | 30.000 | NA | NA | NA | NA |
| 20 | lr | 0.044 | 0.017 | 0.034 | 0.017 | 30.000 | 1.000 | 1.000 | 0.054 | 0.051 |
| 40 | lgbm | 0.068 | 0.011 | 0.021 | 0.014 | 30.000 | NA | NA | NA | NA |
| 40 | lr | 0.019 | 0.013 | 0.013 | 0.014 | 30.000 | 1.000 | 1.000 | 0.067 | 0.065 |

Paired expanded minus original LightGBM differences; MCSE across matched replicates. This is feasibility evidence, not definitive grid selection.

| K | n | test_auc_difference | test_auc_mcse | test_ap_difference | test_ap_mcse | app_auc_error_difference | app_auc_error_mcse |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 5 | 10 | 0.0041 | 0.0064 | 0.0000 | 0.0001 | -0.0893 | 0.0157 |
| 10 | 10 | 0.0042 | 0.0150 | 0.0004 | 0.0004 | -0.1450 | 0.0210 |
| 20 | 10 | 0.0120 | 0.0042 | 0.0004 | 0.0006 | -0.1173 | 0.0161 |
| 40 | 10 | 0.0082 | 0.0035 | -0.0009 | 0.0009 | -0.1107 | 0.0207 |

## Required decisions before definitive claims

- Retain E1 as a documented failed reactivity gate (recommended for transparent reporting), or pre-specify and separately authorize a stronger policy. Do not turn it into a validated clinical mechanism.
- Retain E2/E4/E8 and added comparators as pilots unless the authors separately approve full scaling. No 4-of-5 eligibility or shifted-family confirmation is supported yet.
- E5 precision/burden failures remain. E6 full report required before the event-count claim.
- No real-data phase, or clinical calibration/validation. No manuscript or GitHub changes.

Source: e1_e2_e8_pilot/{completion,reactivity_summary,landmark_summary,monitor_summary}.csv; e4/pilot/tables/summary_estimates.csv; validation_combined/{pilot_summary,replicate_records}.csv. Rebuild using frozen Python environment: python phase2/closeout_pilots.py. AI-assisted extraction and interpretation for author review.
