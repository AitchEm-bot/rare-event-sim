# E3/E4 structural audits — 23 Dec 2026 (Dubai)

## E3
The original six method perturbation tests plus a deliberately leaky interpolation toy passed the test suite (8 tests); a second synthetic-cohort positive-control check plus toy passed (2 tests). Here “passed” for the leaky method means the gate correctly detected its dependence on future measurements. The added comparator score perturbation test also passed. These are feature/score invariance checks, not exhaustive fitted-pipeline or clinical validation.

The original U2 permutes landmark labels globally (not within-patient); the indices are shuffled, but only a small fraction of binary labels changes because positives are rare. A reconstruction over 20 replicates at each K gives:

| K | All labels changed | Original positives changed to negative | Index moved |
|---:|---:|---:|---:|
|5|0.493%|99.499%|99.990%|
|20|2.048%|98.665%|99.991%|
|40|4.345%|98.058%|99.988%|

Source: e3/U2_movement_summary.csv and its 60 replicate rows. Virtually every reassigned positive crosses patients. The original U2 utility analysis uses the original independent test labels, and CV stratifies by original patient event status; the permutation destroys within-patient structure. It is a diagnostic label-randomisation stress test rather than an exact patient-cluster null or a formal type-I-error test. No new fitted utility comparison was run. Retain this distinction.

## E4
The common weekly grid spans days 56–301 (36 landmarks), capped administratively at day 305 for all three horizons, through H=60. At-risk eligibility is unchanged. Two automated grid tests passed. The 120 generated count rows (4 K x 10 development replicates x 3 H) showed identical row IDs and counts across horizons, nested positive labels and every window observable under the simulation follow-up design.

| K | Mean landmark rows at each H=14/30/60 |
|---:|---:|
|5|7089.2|
|10|6966.7|
|20|6716.2|
|40|6261.0|

The horizon-specific original grid produces different instance counts. Exact counts and positives are in e4/fixed_grid_counts.csv. The fitted fixed-grid comparison pilot was launched separately; these structural counts are not results of the fitted comparisons. Full-scale E4 and claim revision remain pending.
