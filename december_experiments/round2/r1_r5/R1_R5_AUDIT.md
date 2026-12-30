# R1 and R5 post-hoc audit — 25 December 2026

## R1: confirm algorithms and reference comparability

The frozen paired engine matches all SHA-256 entries in both E5 and E6 run specifications (40 checks). The implementation distinction is real:
- `engines/paired/src/restest/cusum.py`, lines 72–89: the non-reset statistic is `s`/ `S_mat` and the threshold-dependent alarm process is `s2`/ `A_mat`, explicitly reset to zero after a threshold crossing. The `.alarm` output at lines 106–111 therefore denotes reset-CUSUM alarms. The `.s` output is non-reset.
- `engines/paired/scripts/harmonised_monitoring.py`, lines 82–105: for the archived “run” variant, `m.check_scores` is thresholded directly, yielding non-reset CUSUM scores; implementation at `methods.py` lines 126–131 confirms `check_scores` uses `.s`, whereas `alarms` uses `.alarm`. Archived “native” CUSUM resets and counts each alarm as an episode.
- `engines/paired/src/restest/paired_e5.py`, lines 14, 86–110: all three paired-experiment episode conventions call `CS.run(...).alarm`. Hence the E5/E6 “run” variant is **reset, group consecutive alarmed draws**, not the archived non-reset “run” variant. The E5/E6 native variant uses the reset CUSUM with each crossing counted as an episode, and the detector's consecutive-alarm run convention. The refractory variant also resets; its episode grouping differs. `e5_calibration.py` and `e5_full.py` carry these rules into full E5; `run_e6.py` imports the same full-run engine.

The original manuscript Table 3A extracted the archived non-reset, run-grouped CUSUM in the prodrome-locked window from `draft_monitoring_panel_A.csv`. Table 3B extracted reset, run-grouped CUSUM in the independent study window from `draft_monitoring_panel_B.csv`. The “common run rule” label therefore did not establish a common algorithm or detection window.

**Recommended correction:** use the original **native** reset-each CUSUM and consecutive alarms for supervised predictions in both panels; use study-window detection as the common primary estimand. Preserve the separately defined prodrome-locked and archived non-reset results as sensitivity analyses clearly named. This aligns the algorithm and episode definition but does not turn landmark LR and the detection-specific LR into the same model. A direct, paired detector-versus-non-reset CUSUM comparison is unavailable in the completed E5/E6 record and cannot be inferred from the archived landmark LR, nor can it be inferred from the E5/E6 run-versus-native contrast (both reset). Any new such comparison would require a prospectively specified additional post-hoc simulation/replay approved by the authors.

Direct E5 native, study-window, independent full-refit reference (500 replicates each), derived from archived raw rows; paired differences are detector minus reset CUSUM. OOF and fitted describe the detector calibration protocol; all values are rounded to three decimals. Sensitivity and burden differences are paired by replicate before calculating MCSE:

| K | Detector calibration | Sens. det. | Sens. CUSUM | Sens. gap (MCSE) | Det. burden | CUSUM burden | Burden gap (MCSE) |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 5 | fitted | .321 | .328 | -.007 (.003) | .505 | .510 | -.005 (.003) |
| 5 | OOF | .293 | .328 | -.034 (.007) | .528 | .510 | +.018 (.017) |
| 10 | fitted | .351 | .316 | +.035 (.002) | .506 | .499 | +.007 (.003) |
| 10 | OOF | .343 | .316 | +.027 (.004) | .547 | .499 | +.048 (.012) |
| 20 | fitted | .352 | .309 | +.044 (.001) | .502 | .495 | +.007 (.003) |
| 20 | OOF | .353 | .309 | +.044 (.002) | .528 | .495 | +.033 (.008) |
| 40 | fitted | .372 | .317 | +.055 (.001) | .511 | .514 | -.004 (.003) |
| 40 | OOF | .369 | .317 | +.052 (.002) | .512 | .514 | -.002 (.005) |

Do not interpret a positive sensitivity gap accompanied by increased realised burden as an equal-burden improvement; report both, no band or pass/fail. E5/E6 curves over equal realised burden cannot be produced from the single-target archived detector outputs; they would require new threshold evaluations. The original landmark-versus-CUSUM AMOC results are a different experiment.

## R5: investigate low interval coverage

Computed from all 3,500 E5 and 1,500 E6 output files (140,000 paired records). For each scenario, strategy, alarm rule, detection window and calibration protocol, coverage is counted against the relevant independent reference. Separate columns report conditional (defined interval) and unconditional coverage, MCSE, zero-width interval prevalence, estimated differences and reference gaps. See `r5_coverage_all.csv`; native OOF study-window sensitivity subset `r5_coverage_native_oof_study.csv`.

The exact original 0.090 condition is E5 no-creatinine-signal (N=200,K=5), split-sample validation, OOF calibration, reset CUSUM with run-grouped alarms, study window. Every split contained exactly two event patients. All 500 interval objects were defined. Of these, 415 (83.0%) had zero width, and none of these 415 covered either independent reference. Coverage was 45/500 = .090 (MCSE .013) against the full-refit reference; 74/500 = .148 (MCSE .016) against the corresponding split-fit reference. Thus a reference/fit target mismatch contributes to the low coverage, but switching to the matching split-fit reference does not resolve it.

Under the revised native reset-each convention at the same K and protocol, the result is 45/500 = .090 full-fit and 72/500 = .144 matched split-fit (MCSE .016), with 417/500 zero-width intervals. All 417 miss both reference contrasts. Zero-width native estimates comprise 378 zeros, 38 +1, and 1 −1. The two event patients' sensitivity differences are discrete; patient-resampling of fixed predictions cannot represent between-fit/threshold variability and produces degenerate intervals when the observed event differences coincide. Zero-width intervals are counted as defined, not as missing. These descriptive checks do not prove that discreteness is the only source of undercoverage.

In the code, `paired_e5.py` lines 39–47 computes an event-weighted empirical contrast by multinomial resampling of patients with fixed prediction flags and percentile bounds, not refitting the models. `e5_calibration.py` lines 67–88 computes split-fit and full-fit references separately using the same rule/window/protocol. `paired_e5.py` lines 55–64 retains any finite interval as defined, including width zero. Therefore the observed 9% is reproducible without identifying an implementation bug; the severe undercoverage is a limitation of the narrow bootstrap design and target-reference mismatch. Do not claim general 95% inferential validity from these fixed-prediction percentiles.

Suggested wording preserving manuscript style:
> In the no-creatinine-signal condition with five event patients, each split-sample evaluation set contained two event patients. Under the native alarm rules, the conditional coverage of sensitivity differences was 0.090 against independent full-refit predictions and 0.144 against the corresponding split-fit predictions (500 replicates). Of the 500 intervals, 417 had zero width and none covered either reference difference. Resampling the paired patient-level detection indicators while holding fitted scores and thresholds fixed cannot recover uncertainty from model fitting or threshold calibration. The poor coverage was therefore not resolved by using a reference corresponding to the split-fitted model. Coverage improved with larger event counts, although it remained dependent on the underlying signal and validation strategy.

Alternative original run-grouped result: 0.090 and 0.148, 415 zero-width intervals. Include only if labelled as a distinct reset episode-grouping convention.

## Reproducibility

Run `analyze_r1_r5.py --overlay <existing extracted overlay> --out <new directory>`. Code is a post-hoc aggregation only. It verifies frozen run-spec hashes, files, row counts and uniqueness before writing results. No files in the original overlay or completed simulation outputs were changed, nor were simulations run. Any claims of independent clinical evaluation, complete author review, or new algorithm equivalence remain out of scope.
