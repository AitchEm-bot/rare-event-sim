# Validation comparator feasibility — first 20/20 replicates (23 December 2026)

Exactly five replicates per core K (N=200); three methods per replicate. Only the initial stage is included here, and the predeclared identical 6–10 extension is running. This is a feasibility result, not full-scale evidence. No clinical validation.

## AUROC error relative to independent synthetic test

Values are mean estimate minus weighted independent reference; positive indicates optimism, negative pessimism. Bootstrap estimates use 30 patient-cluster draws (undefined draws not replaced).

| K | Method | Apparent | CV | .632 | .632+ | Mean defined draws |
|---:|---|---:|---:|---:|---:|---:|
| 5 | lgbm | +0.388 | -0.066 | +0.119 | +0.013 | 25.4/30 |
| 5 | lr | +0.209 | -0.074 | +0.062 | +0.019 | 25.4/30 |
| 10 | lgbm | +0.359 | -0.038 | +0.131 | +0.039 | 29.8/30 |
| 10 | lr | +0.149 | -0.010 | +0.050 | +0.019 | 29.8/30 |
| 20 | lgbm | +0.292 | +0.065 | +0.141 | +0.103 | 30.0/30 |
| 20 | lr | +0.111 | +0.034 | +0.061 | +0.056 | 30.0/30 |
| 40 | lgbm | +0.213 | -0.014 | +0.074 | +0.035 | 30.0/30 |
| 40 | lr | +0.080 | +0.019 | +0.043 | +0.040 | 30.0/30 |

Every reported .632+ mean error is closer to zero than its .632 counterpart in this first pilot. With five replicates and 30 bootstrap draws, this is descriptive only (not evidence of universal advantage). At K=5 the mean defined count was 25.4/30 for both methods.

## Paired expanded LightGBM grid versus original

Contrasts below are expanded minus original for exactly matched simulated replicates. Mean and Monte Carlo SE, not a significance test.

| K | Test AUROC difference (MCSE) | Test AP difference (MCSE) | Apparent AUROC error difference (MCSE) |
|---:|---:|---:|---:|
| 5 | +0.0037 (0.0102) | +0.0001 (0.0002) | -0.0916 (0.0159) |
| 10 | +0.0048 (0.0175) | +0.0001 (0.0003) | -0.1444 (0.0275) |
| 20 | +0.0171 (0.0076) | +0.0008 (0.0010) | -0.1256 (0.0164) |
| 40 | +0.0109 (0.0056) | +0.0002 (0.0014) | -0.1053 (0.0302) |

## Nested CV (LR, patient-average Brier only)

| K | NCV coverage | Naive coverage | Mean NCV width | Mean naive width |
|---:|---:|---:|---:|---:|
| 5 | 5/5 | 5/5 | 0.0298 | 0.0239 |
| 10 | 5/5 | 5/5 | 0.0482 | 0.0377 |
| 20 | 5/5 | 5/5 | 0.0538 | 0.0530 |
| 40 | 5/5 | 5/5 | 0.0695 | 0.0648 |

Observed 5/5 coverage for both methods in each cell is not evidence of near-nominal coverage (even 5/5 yields a two-sided exact 95% binomial interval of approximately 0.478–1.000). NCV widths were greater in each cell. Target is inverse-sampling-weighted patient-average Brier, not AUROC or original landmark-average Brier. No claim of superiority or general calibration.

## Next gate

Extension (rep IDs 6–10) was launched after the initial computation completed. Review combined ten-replicate summaries, defined draws, MSE clipping, and method-selection variability before selecting any further full-scale experiment. No change to predeclared methods or settings. Source: validation_pilot/replicate_records.csv, pilot_summary.csv and frozen run_spec.json.
