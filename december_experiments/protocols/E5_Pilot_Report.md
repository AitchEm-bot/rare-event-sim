# Biometrical Journal revision — E5 pilot, 22 December 2026

## What was completed

Following the director's fix.md and the simulation-only decision, implemented the proposed paired patient-cluster bootstrap comparison (E5) in an isolated module. The pilot uses the existing generator, methods, independent weighted synthetic test samples and shared patient partitions. It evaluates LR vs calendar, hybrid vs LR and the 14-day LR detector vs CUSUM. The recorded protocol differentiates study-window vs prodrome-locked monitoring performance. The simpler model is retained when the paired 95% confidence interval does not support superiority of the complex one.

- 7 scenarios: core K = 5, 10, 20, 40; no-creatinine-signal K = 5, 20, 40.
- 10 replicates per scenario, 70 completed, zero failed; 1,000 bootstrap samples per comparison.
- 1,120 replicate comparison records; 112 scenario-level summary rows.
- All 1,120 intervals defined under the prespecified 50% rule; smallest number of defined bootstrap draws was 848 of 1,000.
- 26 targeted tests passed, and the full suite passed 98 tests (two expected all-missing-feature warnings).
- Six workers, approximately 43 seconds for the replicate jobs, excluding reference-cohort generation and reporting. This is measured pilot runtime, not a guaranteed full-run estimate.
- No historical outputs, manuscript text or GitHub remote were modified.

## Pilot gate: computational pass; monitoring calibration flag and precision gate remain

The pilot reveals a material mismatch in the realised alarm burden for the detector in some scenarios. This was not fixed by adjusting the thresholds on test data. Target was 0.5 episodes per patient-year for both methods.

Common consecutive-run rule, means over the 10 pilot replicates (CV-calibrated final methods):

| Scenario | Detector | CUSUM |
|---|---:|---:|
| core K5 | 0.263 | 0.485 |
| core K10 | 0.482 | 0.487 |
| core K20 | 0.503 | 0.506 |
| core K40 | 0.465 | 0.490 |
| null K5 | 0.198 | 0.487 |
| null K20 | 0.442 | 0.503 |
| null K40 | 0.292 | 0.488 |

At core K5, the internal CV detector burden was 0.497 on average, yet five of ten final-model test burdens were below 0.05 (including one effectively zero). In the same pilot, split-trained detectors sometimes alarmed much more or much less than the target. Native and refractory rules show a similar issue. Thus the sensitivity comparison cannot be described as burden-matched in those cases.

Diagnostic (core K5 rep 1 only): recalculated the same scores and thresholds without changing any choices. The common-run threshold from OOF scores was 0.0031266; the final model's test score 99th percentile was 0.0021153 and maximum 0.0034663; internal burden 0.498247 and test burden 0.000047. The OOF and final-model score distributions differ. This illustrates threshold transfer instability; it does not prove that the cause is particular regularisation, folds or any single mechanism. The diagnostic does not alter the pilot.

The maximum MCSE of mean estimated difference was 0.1054, of reference difference 0.0515 and of bias 0.1325 across all pilot summaries. Ten replicates cannot establish power, coverage or reliable event thresholds. Preliminary paired-bootstrap results are provided in the files but must not be pasted into the manuscript or used as definitive findings.

## Recommended next action

Keep E5's existing protocol and failed burden comparison visible. Before full monitoring simulation, specify a separate label-free threshold-calibration sensitivity analysis comparing pooled OOF calibration with final-model development-score calibration, or an independently held-out calibration scheme. Final-model development scores are in-sample and can be optimistic; use independent synthetic test for evaluation, never for choosing thresholds. Review whether the approach achieves an acceptable burden in a new small pilot; do not choose a method based on favourable sensitivity. If mismatch remains, report it as a finding, and avoid single-number claims of superiority at equal burden. The AUROC component is computationally ready for a larger run but needs separate approval and adequate MCSE.

The first pilot was required by fix.md; do not silently replace its results. Phase 1 exact cross-platform replay and complete claim traceability remain explicitly open. E6 (minimum viable events) follows E5, but is not started.

## Files and execution

Copy the new source files to the matching paths in a separate working copy of the correct private repository. notes/E5_PLAN_DRAFT.md and notes/E5_IMPLEMENTATION.md record the dated protocol and implementation choice. Pilot raw/ and tables/ are not submission material. Cache files excluded (regenerated with the original generator). To reproduce the pilot using the earlier Python 3.11.9 lock:

    python scripts/run_e5.py --out results/e5_pilot_copy --workers 6 --reps 10
    python scripts/report_e5.py --run results/e5_pilot_copy
    python -m pytest -q

The pilot runner deliberately rejects non-empty output directories and more than 20 reps per scenario. It is not yet a full run launcher. The diagnostic script was run from the isolated phase2 audit directory, where a test cache exists. No external data were used.

## AI disclosure and decision log

ChatGPT drafted the E5 protocol, implemented and tested the paired procedure, ran the pilot, wrote report generation code and diagnosed the burden mismatch. Alghala directed the work according to the fix.md brief and approved a simulation-only route. Co-author review and scientific decisions remain necessary before final submission. No estimates were selected for publication or adjusted after observing the pilot.
