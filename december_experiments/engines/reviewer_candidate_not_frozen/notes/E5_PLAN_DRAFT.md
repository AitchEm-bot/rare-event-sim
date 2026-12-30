# Biometrical Journal revision: E5 — paired validation of comparative performance

**Draft dated 22 December 2026 (Dubai).** Proposed post hoc addition, not a change to the original analysis plan. No E5 simulations or outcome-based tuning have been performed. Authors must approve the choices below before implementation and pilot runs.

## 1. Aim

We asked whether a paired patient-level bootstrap confidence interval can support claims that one method performs better than another when rejection events are scarce. We also examine whether selecting the simpler method when evidence is inconclusive reduces the loss in performance caused by incorrect method selection.

This addresses E5 in the revision guide and forms the basis for E6, the event-count analysis. It is not a clinical effectiveness study.

## 2. Data-generating mechanisms

Retain the original simulated patient generator, parameter values and independent weighted synthetic test samples. Use the four main scenarios (N = 200; K = 5, 10, 20, 40), H = 30 days, and existing negative-control scenarios at K = 5, 20, 40 (the last in the review grid). The no-creatinine-signal scenarios retain the timing and tacrolimus mechanisms; they are not assumed to imply equal performance for every model pair.

Pilot: 10 replicates per scenario (70 total), using the original replicate numbering and a dedicated evaluation RNG branch documented before execution. Existing archive files are read-only. Full run: provisionally 250–500 per scenario, after the pilot and separate author approval. No inference about power or adequate event counts from the pilot.

## 3. Comparisons and estimands

| More complex method | Simpler comparator | Performance measure |
|---|---|---|
| Logistic regression (LR) | Calendar-only model | Landmark AUROC |
| Hybrid | LR | Landmark AUROC |
| 14-day LR detector (with calendar time) | Patient-specific CUSUM | Event-level sensitivity |

Define each difference as more complex minus simpler. Hold the landmark horizon at 30 days; the detector's training label retains the 14-day definition.

Primary reference: difference between the two final methods fitted on all development patients and evaluated on the same independent weighted test sample, matching the manuscript's target. For a single split, also evaluate the difference between the two split-trained methods on the independent test sample; this distinguishes the target mismatch from estimation error. Both methods use the same evaluation window.

For the monitoring comparison, use the clinically observable 30-day study window for both internal and reference sensitivity as the primary analysis. Also report prodrome-locked test sensitivity separately, and repeat internally using the simulated prodrome window only as a secondary simulation diagnostic. Otherwise the primary coverage assessment would compare different estimands.

## 4. Methods

- Use the same patient-level stratified 5-fold partition for all compared methods and one shared stratified 70/30 split. The current original runner draws new outer folds/splits inside each method; therefore its saved summary values alone cannot produce the proposed paired analysis. Fit and tune methods using the existing code inside each shared training partition. This is a newly specified paired protocol, not an alteration of the old results.
- Generate out-of-fold scores for all methods, and scores on the held-out 30% subset. Ensure preprocessing, tuning and CUSUM parameter estimation exclude evaluation patients.
- For monitoring, calibrate alarm burden without rejection labels to 0.5 episodes per patient-year. For the pooled-CV detector, use pooled out-of-fold calibration scores (matching existing procedure); for CUSUM, calibrate parameters and alarm limits inside each training fold. For split monitoring calibrate both thresholds entirely among split-training patients (detector using inner patient-level OOF scores, CUSUM on training trajectories); score the held-out patients once. Use the established common consecutive-run episode rule as primary to avoid unequal alarm definitions. Report native (CUSUM each alarm, detector runs) and common 30-day refractory rules as sensitivity analyses. Reference thresholds are developed only on development data. Record realised alarm burden for both methods. Do not force a comparison if markedly unequal burdens make it misleading.
- Within each evaluation set, draw 1,000 patient bootstrap samples with replacement. Each draw uses identical patient multiplicities for both methods and retains all their repeated observations. Compute the difference directly for each draw, not the difference between separate interval endpoints. Use the 2.5th and 97.5th percentiles of the defined paired differences. No refitting or threshold recalibration inside this fixed-prediction bootstrap; its limitations are part of the investigation.
- Retain the original bootstrap convention: resample patients without stratifying on observed outcomes; discard draws with undefined metrics (e.g. no rejection cases). Return an undefined interval if fewer than 50% of paired draws are defined; report defined-draw counts, interval failure rates and both conditional and unconditional denominators. Never replace undefined values with zero.
- Select the more complex method only when the lower confidence limit is strictly greater than zero. Otherwise retain the simpler method (including undefined intervals); record inconclusive versus evidence favouring simpler separately. Compare this decision with simple point-estimate selection on the same predictions. On the reference scale, regret is best of the two reference values minus the selected method's reference value. Report pairwise regret, not a claim about selection among all six methods.

## 5. Performance measures

By scenario, method pair, validation strategy and monitoring episode rule, report:
- mean estimated and reference difference, bias, empirical SD and MCSE;
- mean interval width, fraction of intervals defined, and 95% coverage among defined intervals (also report unconditional rate);
- proportion of intervals entirely above or below zero; frequency of correct direction among decisive intervals plus proportion decisive overall;
- false superiority calls (lower bound > 0 despite reference difference <= 0) and wrong-direction calls; report denominators among eligible replicates;
- selection frequency, accuracy against reference ranking, mean regret and paired regret difference (with MCSE);
- for monitoring, test and internal alarm burden, and sensitivity.

Do not call every positive or decisive CI in a no-creatinine-signal scenario a false positive: a calendar or tacrolimus signal can still favour a model. A formal null calibration or equivalence margin for E6 requires separate justification before examining E6 results. Reference performance is a finite synthetic-test estimate, not error-free population truth; near-zero differences and undefined intervals must be interpreted carefully.

## 6. Implementation and acceptance checks

Use an isolated module and output directory, leaving the historical pipeline and records unchanged. Separate RNG streams for common partitions, model fitting and paired bootstrap; document exact keys in implementation. Before the pilot:
1. identical scores give zero paired difference and [0, 0] interval when defined;
2. swapping method order reverses estimates and interval sign;
3. patient multiplicities are identical for both methods and all of a patient's visits;
4. no-event/no-positive cases produce undefined metrics; an undefined CI abstains;
5. same patient folds and split masks, with disjoint training/evaluation patients;
6. later measurements cannot change earlier scores (existing leakage checks);
7. event detection and burden match existing monitoring functions; no threshold uses independent test labels;
8. deterministic seed replay and output schema checks; do not claim bitwise agreement with original Windows runs.

Pilot acceptance: every planned scenario has ten completed replicates; document failures, missing values, realised burden, run times and MCSEs. Investigate numerical exceptions transparently. Do not tune based on desired outcomes. If changes are required, date and record them before further runs. Plan full replicate counts using precision; a target paired mean MCSE <= 0.01 is a criterion for final reporting, not a guarantee from 250 runs.

## 7. Proposed Table B4 addition (Overleaf draft)

```latex
Paired patient-level bootstrap intervals for comparative performance (E5)
& Post hoc
& Specified during the journal revision on 22 December 2026, before conducting the additional simulations, to assess whether confidence intervals support reliable method selection when rejection events are scarce. \\
```

Do not insert as a completed experiment until approved and performed. Retain the original plan, and add an approved dated specification to notes/ before running E5. Record ChatGPT's code inspection, protocol drafting and later implementation assistance in the decision log and final AI disclosure.

## 8. Decisions for the authors

- Path B, simulation-only, confirmed by Alghala on 22 December 2026. Real-data assessment remains a limitation and future direction.
- Phase 1 exception: exact cross-platform replay and full reduced workflow remain open. Explicit approval is required to proceed beyond planning while these are outstanding.
- Approve shared partitions, the 14-day LR detector with calendar feature, the study-window primary comparison, common-run primary burden definition and the abstention rule. Alternative monitoring reference: retain prodrome-locked test as primary, but do not call study-window internal interval coverage of that different estimand ordinary CI coverage.
- Approve the ten-replicate pilot before it is launched; approve larger runs only once the pilot is reviewed.
