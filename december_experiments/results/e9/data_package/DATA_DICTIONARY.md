# Synthetic simulation data dictionary — reviewer package draft

The Parquet files contain simulated patient-level experiment summaries, not real clinical observations. The raw E8 event rows use synthetic identifiers that are meaningful only within their reference scenario. Report tables derive from raw records using the frozen scripts. Scenario names index the parameter settings in the original grid YAML files and the revision run specifications. Never pool different scenarios, horizon definitions, decision protocols, or reference targets without defining an estimand first.

## Original landmark and monitoring records; E1/E2/E8 landmark and E4
- Key: scenario, rep, horizon, method, strategy, metric. `rep` is simulated development dataset index, not a patient identifier.
- `horizon`: days for landmark outcome windows; review-specific auxiliary strategy/metric records may have other roles, as defined by the original runner.
- `method`, `strategy`, `metric`: categorical labels specifying estimator, validation scheme and measure.
- `value`: computed estimate for the indicated metric; `true`: finite independent synthetic test reference; `true_alt`: secondary reference where defined. Both references depend on the method/validation settings; not population truth.
- `ci_lo`, `ci_hi`: interval endpoints in the metric's units, if defined. Missing values mean unavailable/not applicable, never zero.
- AUROC and average precision (AP) are dimensionless; alarm rates are episodes per patient-year, sensitivity is fraction of event patients caught, lead time is days. Timing rows are computational diagnostics, excluded from numerical replay comparisons.

## E5 and E6 paired comparisons
- Key: scenario, rep, pair, strategy, rule, window, metric, protocol.
- `estimate`: signed method A minus method B comparison; `ci_lo`/`ci_hi`: paired fixed-prediction interval; `n_defined`: valid bootstrap draws; `interval_defined`: interval availability.
- `reference`: signed independent full-refit test comparison; `reference_split`: alternate split-trained reference; comparisons against these are kept separate.
- `call`: interval direction (positive, negative, or zero for inconclusive); `pick_complex`, `point_pick_complex`: selections under interval rule and point-estimate rule respectively. `regret`, `point_regret`: loss relative to best reference method under respective selections. Complex here is method A by pair convention, not universal algorithmic complexity.
- `pair`, `strategy`, `rule`, `window`, `metric`, `protocol`: exact experimental factors; missing/nonapplicable alarm columns remain missing for landmark comparisons.
- `n_eval_events`: number of development evaluation events as used by the relevant strategy.
- `internal_burden_a/b`, `test_burden_a/b`, `split_test_burden_a/b`, `calibration_burden_a`, `split_calibration_burden_a`: total episodes per patient-year at respective validation/calibration/reference stage. These are not false alarms per patient-year. `threshold`, `cv_threshold_min/max` are detector score thresholds, method-specific units.
- `independent_detector_sensitivity`, `independent_cusum_sensitivity`, `split_detector_sensitivity`, `split_cusum_sensitivity`: proportion caught in corresponding reference and window.

## Variant development diagnostics
- One record per scenario/rep: K and n_events are event counts, family labels timing/reactivity mechanism. median_diagnosis_lag in days. near/prior_draws are counts, near/prior_persondays exposure, near/prior_density draws per person-day, density_ratio near divided by prior. n_retests/n_triggered/n_protocol classify visit mechanisms.

## Variant and additional monitor summaries
- Key: scenario, rep, method, episode_rule, window, plus start_day where present. K event count and family scenario category.
- `threshold`: calibrated score threshold; `dev_burden`: development total episodes per patient-year; `burden_py`: independent reference total episodes per patient-year; `fa_py`: false episodes per patient-year outside the specified true-positive windows.
- `sens`: weighted event detection proportion; `lead`: weighted median diagnosis lead among caught events (days); `lead0_mean`: weighted mean lead over all events, with misses assigned zero. `pre_onset_share_caught` and `post_onset_share_caught`: among caught events. `diagnosis_before_start_share` and oracle A/B missing shares: all events denominator.
- `start_day`: administrative monitoring-start day (actual start also requires baseline eligibility); `episode_rule`: run, each, or 30-day refractory as specified; `window`: study or true prodrome-locked definitions.

## Variant E8 caught-event data
Only caught reference events appear; cannot recover all-event sensitivity from this table alone. `synthetic_event_id` identifies a synthetic reference patient and may repeat across detectors and replicate models. `weight` is the reference sample weight. `first_alarm`, `onset`, `diagnosis` are times in days; `onset_to_A`, `A_to_B`, `B_to_diagnosis`, `alarm_minus_onset`, `diagnosis_lead` are signed or interval durations in days. A is noiseless threshold-crossing day and B is audit-defined observed scheduled-draw crossing, when defined. `headroom_fraction` is diagnosis lead divided by oracle B-to-diagnosis duration, only when denominator positive and alarm is post-onset; it can exceed one. `alarm_before_B` is a flag, not a validation error.

## Validation pilot / calendar NCV
- K, rep, method index core event count, development replicate, model. `params` logs fitted hyperparameters where available. app/test/cv auc and ap are apparent, independent reference and cross-validation measures.
- boot_defined, boot_undefined, boot_one_class_train count bootstrap outcomes; oob_auc is out-of-bag AUROC; auc632/auc632plus, relative_overfit, weight632plus are cluster-resampled validation quantities; see the frozen pilot script for conventions.
- ncv_patient_brier / patient_cv_brier: patient-averaged held-out squared prediction loss, not row-averaged Brier and not AUROC. ncv_mse_unclipped/mse describe nested-CV uncertainty (nonnegative clipping applied as documented); ncv_lo/hi and naive_lo/hi contain pilot interval endpoints; ncv_covered/naive_covered indicate inclusion of finite independent test_patient_brier. ncv_patients is the count contributing to outer-fold loss.
- Missing fields for a method signify that procedure was not performed. Do not interpret pilot counts as full-scale evidence.

Automated storage types and file inventory: parquet_schema.csv and dataset_inventory.csv. The file inventory records a scan snapshot and can lag live computation. All E5/E6 files listed at scan are additionally checked for expected row count and unique estimand keys; this is structural validation, not scientific validity. Final package must include a complete provenance manifest, human-reviewed field/estimand definitions and a frozen master script.
