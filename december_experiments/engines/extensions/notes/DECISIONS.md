# DECISIONS

The decisions left open in PLAN.md §12. The user asked Claude to research and take them (2026-10-04). Each has evidence and a reversal cost; later implementation decisions are appended below.

## D1. What "apparent" means → report BOTH, with standard names

- **Decision.** "Apparent" = resubstitution performance (fit and evaluate on the same development cohort), as in Harrell et al. (1996) and Steyerberg et al. (2001). "Estimated" = the figure an internal-validation strategy reports (70/30 split, 5-fold CV pooled and fold-mean, 5×5 repeated CV, Harrell optimism-corrected bootstrap).
- **What every strategy reports.** Its error against the truth, `estimate − θ_true`. The brief's "optimism = apparent − true" is the resubstitution row of that table.
- **Evidence.** Both definitions are standard in the prediction-model literature [R27, R28]. Keeping them separate prevents the most common misreading: confusing "optimism of resubstitution" with "bias of cross-validation".
- **Reversal cost.** None. Both are computed.

## D2. Scope → monitoring from day 30; events in days 60–365

- **Decision.** As planned.
- **Evidence.**
  - Delayed graft function affects 26% of adult recipients (SRTR 2022/2023 [R3]). That makes creatinine in weeks 1–4 a recovery curve, not a stable personal baseline.
  - KDIGO handles that phase with biopsies, not trend monitoring: biopsy every 7–10 d during delayed function, and if expected function is not reached within 1–2 months (recs 9.3–9.4 [R9]).
  - A trajectory monitor needs a stable reference first. The cost is losing the earliest rejections, which are the most frequent (most first-year rejections fall within 6 months [R13]). This is stated as a limitation.
- **Reversal cost.** A config change: `events.window`, `schedule` start.

## D3. Tacrolimus variability → patient-level risk factor (HR 2.40), not a pre-rejection signature

- **Evidence.**
  - IPV ≥ 30% is associated with biopsy-proven rejection, HR 2.40 (95% CI 1.25–4.60), with IPV measured on days 90–180 [R11]. The TDM consensus discusses IPV as a prognostic marker [R12].
  - Nothing found supports a short pre-diagnosis instability "prodrome", which is what the old v1 generator simulated.
- **Consequence.** Supervised models can exploit a legitimate risk factor that CUSUM, which uses creatinine only, cannot. Arm `F` (HR = 1) isolates the effect.
- **Reversal cost.** Arm F already covers it.

## D4. Optional M5 (fixed RCV rule) → INCLUDE

- **Decision.** Alarm when 2 consecutive draws exceed the personal baseline by more than 15%. The landmark score is min(last two log-ratios).
- **Evidence.**
  - Reference-change-value delta checks were proposed specifically for creatinine after kidney transplantation: RCV 14.5% [R7]; 18.1% best for flagging rejection or complications [R8].
  - The rule has no learned parameters, so it separates *evaluation noise* (few events) from *fitting noise* (learning from few events).
  - Cost is negligible.
- **Reversal cost.** Drop from `methods` in the config.

## D5. Two detection windows → YES

- **Decision.** A study-style window [E−30, E−1], which is what a real study can compute, and a true window [E − L − 7, E−1], locked to the simulated prodrome and used only for evaluation.
- **Evidence.**
  - Early-warning evaluation is about timeliness against false alarms (AMOC [R21]).
  - In the old project, alarms that fired before the biology began were counted as "lead" (twin "lead" 111–163 d; 26–53% of daily alarms before onset; LEARNINGS §3). Reporting both windows quantifies how much reported lead time is prognosis rather than detection.
- **Reversal cost.** None. Both are computed.

## D6. Compute → FULL design (48 scenarios, 13,000 replicates); adapt only if needed

- **Decision.** Run the full grid in the background with resumable per-replicate outputs. If the pilot measures more than ~30 h, cut in this order: the 8 bracket scenarios, then arms to n_sim = 200, then bootstrap B = 50. Any cut is recorded here.
- **Why.** The user asked for a full run and is away. A long background run costs nothing in attention, and a resumable design survives usage-limit pauses. The Windows sleep inhibitor is held only while the run is active.

---

## Implementation decisions (appended during Phase 3–4)

(Recorded as they are taken.)

### D7. Every alarm threshold is calibrated label-free to the same total alarm burden

- **Decision.**
  - Monitoring thresholds for all methods are chosen on development data so that the total alarm burden equals **0.5 alarm episodes per patient-year**. The total counts every episode over all monitored time, whether true or false. Labels are not used.
  - For CUSUM this means h by bisection (reset recursion, 'each' episodes). For ML scores it means a threshold on check-time scores ('run' episodes).
  - For ML methods, the threshold used for the CV and test evaluations is calibrated on out-of-fold check scores. The apparent evaluation uses in-sample scores.
  - The RCV rule keeps its fixed clinical threshold (log 1.15). Its AMOC points use calibrated thresholds.
  - Burden-matched comparisons are also reported at 0.1, 0.25, 1, 2 and 4 per patient-year (AMOC).
- **Why.**
  - Comparing sensitivities at different alarm rates is meaningless.
  - Calibrating to false alarms would need labels, which are rare and noisy here. Total burden is what a clinic experiences, and it can be computed from unlabeled data.
  - The old project tuned CUSUM to a false-alarm target using labels (LEARNINGS §3).
- **Reversal cost.** Config `analysis.fa_target_per_year` and `fa_targets_amoc`.

### D8. Keep the pre-specified data-generating defaults (no post-hoc tuning of difficulty)

- **Check run.** Before the pilot, a learnability check fitted the methods on one large development cohort (N = 10,000, K = 1,000; well-powered) and scored the default test cohort. Test AUROC:

  | Method | H = 14 | H = 30 | H = 60 |
  |---|---|---|---|
  | Oracle (full-information ceiling) | 0.83 | 0.78 | 0.75 |
  | Calendar | 0.71 | 0.70 | 0.69 |
  | LR | 0.73 | 0.72 | 0.70 |
  | LGBM | 0.75 | 0.73 | 0.70 |
  | Hybrid | 0.74 | 0.72 | 0.70 |
  | CUSUM | 0.57 | 0.53 | 0.51 |
  | RCV | 0.55 | 0.52 | 0.51 |

- **Decision.** Keep the defaults from PARAMETERS.md. Do not increase the prodrome length or rise to make the methods "look better".
- **Why.**
  - The landmark task is genuinely hard under the sourced parameters: a median 14-day prodrome is shorter than the 30-day horizon, so most positive landmarks show no signal yet. That is a finding, not a defect.
  - Raising the signal after seeing results would be outcome-driven tuning of the data-generating mechanism.
  - The signal, prodrome and noise arms, plus the easy/hard brackets, already show how conclusions move with difficulty.
  - In the frame where it belongs (monitoring at matched alarm burden), CUSUM is competitive.

### D9. Truth and reference definitions

- **Truth.** "True" performance is the performance of the **final model** (fitted on all development data, with the same tuning) on the scenario's large independent test cohort. Internal-validation estimates are compared with it: optimism = estimate − true.
- **Split strategy.** It has a second reference, `true_alt`: the 70% model's own test performance.
- **Test cohort.** 50,000 patients per scenario, from a seed branch that no development cohort uses (disjoint patient ids). It is subsampled to at most 1,500 events and 4,000 non-events, with inverse-sampling weights, so weighted metrics estimate population values.
- **Oracle.** A reference, not a method. It is the full-information ceiling: it sees the noise-free prodrome when one is visible at t, and otherwise uses the true conditional window risk (relative risk × event-time mass).

### D10. CUSUM landmark score

- **Decision.** CUSUM's landmark score is the non-reset statistic S at the latest draw ≤ t. Alarms use the reset recursion with the calibrated h.
- **Why.** The non-reset S is a monotone evidence summary suitable for ranking; resetting would make the score depend on alarm history. Both are causal.

### D11. Negative-control block for the monitoring frame (post-hoc addition, flagged as such)

- **Observation (pilot).** At matched alarm burden, the supervised scores (LR, LightGBM, hybrid) showed longer "lead times" than CUSUM, but lower sensitivity. Their scores carry risk-factor information: time since transplant and tacrolimus variability. Some alarms can therefore land inside a detection window without any creatinine signal, and the 30-day study window makes this worse.
- **Decision.** Add two scenarios in which every rejection has no creatinine rise (`subclinical_fraction: 1.0`), at K = 5 and K = 20, with 250 replicates each. Every "detection" there is chance or prognostic. A method's sensitivity above this null measures genuine detection.
- **Status.** Decided after seeing pilot results, so it is reported as a post-hoc negative control. It does not change any pre-specified estimand. The scenarios run after the main grid; the grid is resumable, so only the new jobs run.
- **Also added (reporting only).** Interval coverage is also scored against the *expected* performance, the replicate mean of the truth. That is the quantity cross-validation targets (Bates, Hastie & Tibshirani 2024).

### D12. Core K = 5 extended to 1,000 replicates (pre-specified rule, applied late)

- **Rule (PLAN.md §5, n_sim justification).** "If SD > 0.12 at K = 5, that core cell goes to n_sim = 1000."
- **Pilot.** The SD of (estimate − truth) for AUROC at K = 5 was 0.15–0.21 for the split and CV strategies, so the rule applies.
- **What happened.** The rule was missed when the full grid was launched with 500 replicates. It was noticed while the paper's MCSE paragraph was being written, before any result was finalised.
- **Correction.** Replicates 501–1000 for `core_K5` run after the main grid (configs/grid.yaml now lists n_sim 1000; the runner is resumable). This adds about an hour. Seeds depend only on the replicate index, so the first 500 replicates are unchanged.
- **Totals.** 50 scenarios and 14,000 replicates.

### D13. Harmonised alarm-episode sensitivity analysis (post hoc, flagged as such)

- **Concern (self-review, 2026-10-12, after the main results).** In the monitoring frame every reset CUSUM alarm counts as one episode ('each'), while score-threshold methods merge consecutive alarmed draws into one episode ('run'). The methods are therefore charged for alarms differently, and a reviewer could argue that the comparison at a matched burden is not like-for-like.
- **Decision.** Re-score every monitoring method (LR, LightGBM, hybrid, CUSUM, RCV) at burden targets 0.1, 0.25, 0.5 and 1 per patient-year under two common rules, each recalibrated without labels on development data:
  - `run`: every method alarms when its score exceeds a threshold, and consecutive alarmed draws form one episode. For CUSUM the score is its non-reset statistic S.
  - `refr30`: every method keeps its own alarm mechanism (reset CUSUM; thresholded scores), and a patient's alarms at most 30 days apart form one episode (`episode_starts(..., "refractory30")`).
  - `native` (the main-analysis rules) is recomputed on the same fits, so comparisons are paired. For CUSUM and RCV it reproduces the main run exactly; for the ML models the out-of-fold thresholds use fresh folds (spawn key 13), so they differ slightly from the main run.
- **Scope.** All core replicates (2,500) and the first 100 replicates of each of the 46 other scenarios (4,600), 7,100 in total. Code: `scripts/harmonised_monitoring.py`; output: `results/harmonised/`.
- **Status.** Post hoc. It does not change any pre-specified estimand or main result, and it is reported as a sensitivity analysis.

### D14. Review run: supervised detectors, CUSUM-adverse arms, event-timing arms, time-stratified AUROC (post hoc, flagged as such)

- **Trigger.** An independent AI review of the manuscript (14 Oct 2026; paper/REVIEW_2026-10-14.md). The user asked for the "big run" on 14 Oct.
- **Status.** Everything below is post hoc: decided after the main results and the review. No pre-specified estimand or main result changes. It is reported as a set of sensitivity analyses and listed in Appendix Table B4.
- **Code.**
  - `scripts/review_run.py` and `configs/grid_review.yaml` produce `results/review/`.
  - New modules and settings:
    - `src/restest/detectors.py`;
    - generator options in `configs/base.yaml`, whose defaults leave every cohort bit-identical. This was verified by hashing the cohorts of six scenarios, two replicates each, plus a test cohort, before and after the change.
  - `metrics.auroc_strat*`.
  - Two new monitoring summaries: `lead0_mean`, the mean warning days over all events with undetected events counted as 0; and `alarm_draws_py`, alarmed draws per patient-year.
  - Tests: `tests/test_review.py` (14 new; 92 in total pass).
- **Main pipeline unchanged.**
  - Core replicates re-run with the main seeds and horizons reproduce every published record exactly, with 0 differing values. Three replicates were checked before launch; the whole core grid is checked after the run.
  - That exactness needs single-threaded BLAS, which the grid workers use. Multithreaded BLAS changes values only at rounding level (≤ 3e−6).
- **1. Supervised detectors (reviewer: "prediction models scored as detectors").**
  - Twelve monitors trained on the monitoring instances themselves, meaning every post-baseline draw with features as of that draw:
    - **learners:** LR, LightGBM and the hybrid;
    - **labels:** `d14`, rejection diagnosed within 14 days after the draw (computable in a real study), or `prod`, the draw lies inside the simulated prodrome (not computable; an upper bound for supervised training);
    - **calendar:** each with and without time since transplant (`_nc`).
  - Tuning is nested within the training patients.
  - Thresholds work as for every monitor: label-free, on out-of-fold scores, at 0.5 episodes per patient-year. AMOC at 0.1–4 and the refractory-30 rule are also scored.
  - Detectors use their own random stream (spawn key 14), so they leave the main pipeline's numbers untouched.
- **2. CUSUM-adverse arms (reviewer: "stationary baseline with i.i.d. noise; exogenous diagnosis").** Each runs at K = 5, 20 and 40 with 250 replicates. All values are ASSUMPTIONS, chosen as clear stresses rather than estimates.
  - `ar`: half the residual variance follows an Ornstein–Uhlenbeck process with τ = 30 d. Lag-7 correlation is 0.40 and lag-30 correlation 0.19; the marginal SD stays 0.07.
  - `heavytail`: Student-t residuals with 3 df, scaled to SD 0.07.
  - `recovery`: the graft is still recovering at day 30. Creatinine starts a median 15% above its settled level (log-SD 0.5) and the excess decays with τ = 30 d, which inflates the personal baseline by a median ~11%.
  - `drift015`: the personal-drift SD is 0.15 per year (3× the default).
  - `triggered`: creatinine-triggered diagnosis.
    - The rejection starts at E − L and its creatinine keeps rising at the same log-linear slope until diagnosis.
    - Diagnosis is the earliest of: a for-cause biopsy 2–7 days after the first post-baseline draw ≥ 1.20 × own baseline; a protocol biopsy at day 90 (half the patients); or symptomatic presentation once the rejection has lasted 2L (capped at day 365).
    - In a large cohort: 60% for-cause, 7% protocol, 33% presentation. The median true rise at diagnosis is 0.45, against 0.30, and 73% of last pre-diagnosis draws are ≥ 1.2 × baseline, against 28%.
    - A first version only allowed diagnosis to come *earlier* than E. It moved 18% of diagnoses by a median of 4 days, too weak to test the concern, and was replaced before any run.
  - `adverse`: all five together.
- **3. Event-time distribution (reviewer: "event timing not varied").** `timing50` (scale 50 d; 92% of rejections by day 180, against 75%) and `timingflat` (scale 10^6 d, i.e. uniform over days 60–365), at K = 5, 20 and 40.
- **4. Time-stratified AUROC (reviewer: "pooled landmark AUROC largely measures calendar time").**
  - `auroc_ts` is the concordance over positive–negative pairs from the same landmark day: the per-landmark AUROCs averaged with weights equal to their numbers of pairs.
  - A calendar-only score is exactly 0.5.
  - It is computed for every method and strategy alongside the pooled AUROC, with bootstrap CIs.
- **5. Negative control for the detectors.** `nullsignal` at K = 20 and 40 (no creatinine rise).
- **6. Truth-cohort resolution (reviewer: "the truth has its own noise").** `scripts/truth_cohorts.py` fits the final models of the first 100 replicates of each core K. It then scores them on the main test cohort and on four further independent test cohorts, each with its own seed branch.
- **Size.** 30 scenarios and 9,000 replicates: the core grid as in the main run (2,500), 24 arm scenarios at 250 each (6,000), and 2 control scenarios at 250 each (500). Of these, 25 are new: the 24 arms and nullsignal_K40. The core grid and nullsignal_K20 re-use the main seeds. (An earlier version of this entry said 31 scenarios by mistake; corrected on 15 Oct.) The estimate was about 7–8 h with 14 workers.
- **Outcome (15 Oct 14:48).** 9,000/9,000 replicates, 0 failures; actual run time about 17 h of compute over two user-requested pauses (~100 s per arm replicate in the pool, ~110–170 s per core replicate). Exact reproduction: 2,750 re-run replicates (core grid + nullsignal_K20), 2,267,250 records, 0 differing. Results in RESULTS.md (§4, D14) and paper Section 3.9. Main revision of the conclusions: detectors trained for detection match CUSUM from K ≈ 10 and lead from K = 20; CUSUM-adverse noise costs CUSUM a quarter to nearly half its sensitivity; time-stratified AUROC is 0.53–0.58 for every method.
