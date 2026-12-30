# Calendar nested-CV patient-Brier pilot — 23 Dec 2026
40/40 replicates; 10 per K. NCV uses the BHT MSE idea adapted to patient-average Brier, 5 patient folds and 3 repetitions, no optional sample-size bias correction. The test target is inverse-sampling-weighted patient average Brier. It differs from original landmark-weighted Brier and AUROC.

| K | NCV | Naive coverage | Mean NCV width | Mean naive width |
|---:|---:|---:|---:|---:|
|5|9/10|9/10|0.0303|0.0238|
|10|10/10|10/10|0.0460|0.0388|
|20|10/10|10/10|0.0535|0.0506|
|40|10/10|10/10|0.0664|0.0641|

No detected coverage gain at this small replicate count. Intervals are wider under the NCV adaptation; near-nominal coverage is not demonstrated because the 10-replicate MC uncertainty is substantial, fixed K violates an i.i.d. sampling interpretation, and the evaluation concerns a different metric. Both intervals can extend beyond [0,1] because normal intervals are reported untruncated. Full validation including LR is incomplete; no claims about AUROC intervals.

Source: calendar_ncv_pilot/pilot_summary.csv and replicate_records.csv; specifications and implementation in bj_extensions/notes/BJ_VALIDATION_PILOT_SPEC.md and scripts/bj_calendar_ncv_pilot.py.
