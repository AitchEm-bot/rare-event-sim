# E6 final computational review — author decision required

Runner success marker, 1,500 raw replicate files, 798 grouped report rows verified. The upstream full report checks exact replicate coverage, key uniqueness, 42,000 comparison records and all 300 pilot-file hashes. This review uses existing outputs only, not new fits. No universal threshold conclusion.

## Gate counts

| stage | no_creatinine_signal | metric | cells | correct_decision_80_point | correct_decision_80_lower95 | paired_bias_mcse_le_001 | mean_burden_gate | coverage_min | coverage_max | max_bias_mcse |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| E6_all250 | False | auroc | 18 | 0 | 0 | 18 | NA | 0.832 | 0.968 | 0.003 |
| E6_all250 | False | sensitivity | 108 | 0 | 0 | 108 | 0 | 0.528 | 0.960 | 0.007 |
| E6_all250 | True | auroc | 18 | 0 | 0 | 18 | NA | 0.820 | 0.972 | 0.003 |
| E6_all250 | True | sensitivity | 108 | 11 | 4 | 105 | 0 | 0.476 | 0.936 | 0.011 |
| E6_new200 | False | auroc | 18 | 0 | 0 | 18 | NA | 0.830 | 0.965 | 0.004 |
| E6_new200 | False | sensitivity | 108 | 0 | 0 | 108 | 0 | 0.550 | 0.970 | 0.007 |
| E6_new200 | True | auroc | 18 | 0 | 0 | 18 | NA | 0.820 | 0.970 | 0.004 |
| E6_new200 | True | sensitivity | 108 | 10 | 4 | 101 | 0 | 0.485 | 0.945 | 0.012 |

The 80% rule is the proportion of nonzero-reference comparisons in which the paired interval excludes zero in the correct direction. It is not accuracy, power under a formal point null, or sensitivity. The lower exact confidence bound reaching 80% is distinguished from the point estimate reaching 80%. AUROC rows have no alarm-burden test. Bias MCSE is not the only precision consideration; inspect every headline estimand and regret MCSE.

## Fixed-10% signal arm, primary CV contrasts

| stage | K | pair | protocol | correct_decisive_rate | correct_decisive_ci_lo | correct_decisive_ci_hi | coverage_conditional_rate | bias_mcse | detector_test_burden | cusum_test_burden | within_replicate_both_gates_mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| E5_full | 20 | hybrid-lr | landmark | 0.046 | 0.029 | 0.068 | 0.856 | 0.002 | NA | NA | NA |
| E6_all250 | 40 | hybrid-lr | landmark | 0.072 | 0.043 | 0.111 | 0.832 | 0.002 | NA | NA | NA |
| E6_all250 | 80 | hybrid-lr | landmark | 0.080 | 0.050 | 0.121 | 0.888 | 0.001 | NA | NA | NA |
| E6_all250 | 160 | hybrid-lr | landmark | 0.160 | 0.117 | 0.211 | 0.876 | 0.000 | NA | NA | NA |
| E5_full | 20 | lr-calendar | landmark | 0.104 | 0.079 | 0.134 | 0.866 | 0.002 | NA | NA | NA |
| E6_all250 | 40 | lr-calendar | landmark | 0.060 | 0.034 | 0.097 | 0.896 | 0.002 | NA | NA | NA |
| E6_all250 | 80 | lr-calendar | landmark | 0.028 | 0.011 | 0.057 | 0.908 | 0.001 | NA | NA | NA |
| E6_all250 | 160 | lr-calendar | landmark | 0.028 | 0.011 | 0.057 | 0.908 | 0.001 | NA | NA | NA |
| E5_full | 20 | lr_d14-cusum | fitted | 0.018 | 0.008 | 0.034 | 0.776 | 0.004 | 0.502 | 0.493 | 0.082 |
| E6_all250 | 40 | lr_d14-cusum | fitted | 0.100 | 0.066 | 0.144 | 0.904 | 0.004 | 0.491 | 0.487 | 0.104 |
| E6_all250 | 80 | lr_d14-cusum | fitted | 0.244 | 0.192 | 0.302 | 0.928 | 0.002 | 0.484 | 0.481 | 0.160 |
| E6_all250 | 160 | lr_d14-cusum | fitted | 0.488 | 0.425 | 0.552 | 0.948 | 0.002 | 0.482 | 0.483 | 0.232 |
| E5_full | 20 | lr_d14-cusum | oof | 0.018 | 0.008 | 0.034 | 0.728 | 0.005 | 0.528 | 0.493 | 0.052 |
| E6_all250 | 40 | lr_d14-cusum | oof | 0.092 | 0.059 | 0.135 | 0.888 | 0.004 | 0.494 | 0.487 | 0.076 |
| E6_all250 | 80 | lr_d14-cusum | oof | 0.204 | 0.156 | 0.259 | 0.916 | 0.002 | 0.491 | 0.481 | 0.140 |
| E6_all250 | 160 | lr_d14-cusum | oof | 0.472 | 0.409 | 0.536 | 0.920 | 0.002 | 0.485 | 0.483 | 0.228 |

K20 is the E5 reference anchor with 500 replicates; K40–160 are E6 with 250 per condition. E6 new-only 200 is a sensitivity analysis excluding the pilot, not independent clinical validation. Both signal and no-creatinine-signal arms and all new-only rows are in e6_headline_review.csv. Near-zero-reference comparisons and exact MC intervals are retained in e6_gate_review_all_cells.csv.

Only cell-level descriptive results are authorized at this point. Author review must define which headline comparisons meet precision and coverage expectations, and whether burdens are sufficiently comparable. No claim of a universal minimum count, exact point-null type I error, clinical calibration or accuracy. Pilot comparators, E1 failed density gate, E2 holdout and external validity remain independent limitations.

Source: e6_full/tables/decision_rates_full.csv; e6_full/tables/BJ_E6_Full_Report.md. Rebuild: python phase2/closeout_e6.py after the approved runner and report exit successfully. AI-assisted summary, author review pending.
