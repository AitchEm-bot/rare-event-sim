# PLAN: AI reliability under rare-event conditions (simulation study, ADEMP)

**Working title.** AI Reliability Under Rare-Event Conditions: A Synthetic Longitudinal Study of Kidney Transplant Rejection Monitoring.
**Research question.** How do supervised ML and trajectory-monitoring methods behave in low-event kidney transplant rejection monitoring, and what validation checks are needed before performance claims can be trusted?
**Target.** *Health Information Science and Systems* (backup: *Health and Technology*). This is a methods/simulation paper. Every result is stated "under these synthetic conditions". No result implies clinical accuracy, and nothing here "detects rejection".

Structure follows Morris, White & Crowther (Stat Med 2019) [R17]: **A**ims, **D**ata-generating mechanisms, **E**stimands, **M**ethods, **P**erformance measures. Parameter provenance is in `PARAMETERS.md`, and lessons from the old project are in `LEARNINGS.md`.

**At a glance:**
- 48 scenarios and 13,000 replicate development cohorts.
- 4 methods (+1 optional) × 5 internal-validation strategies, each compared with the true performance measured on a large independent cohort.
- Estimated full-grid runtime ≈ **15 h** on this laptop (plausible range 10–22 h, §11); a lean variant takes ≈10 h.

---

## 1. Aims (A)

1. **Primary.** Measure how far the performance reported by usual internal validation departs from true performance as rejection events become rare (5, 10, 20 and 40 events in 200 patients). Methods: a calendar-only baseline, supervised ML (logistic regression, LightGBM), per-patient CUSUM trajectory monitoring, and a CUSUM-feature hybrid.
2. Quantify instability:
   - how much estimates vary between replicate cohorts ("seeds");
   - CI width and **coverage**;
   - how often the apparent ranking of methods differs from the true ranking.
3. Compare monitoring behaviour (sensitivity, false alarms per patient-year, lead time) of CUSUM vs ML, and how reliably each can be *estimated* from few events.
4. Test how conclusions depend on prediction horizon (14/30/60 d), prodrome length, signal strength, measurement noise, missing data, follow-up frequency and cohort size.
5. Turn the results into a **validation checklist** for low-event studies (Phase 4).

**Not aims:** estimating real-world accuracy, recommending a clinical tool, or modelling early post-operative rejection.

---

## 2. Data-generating mechanisms (D)

### 2.1 Patient model

Patient *i*, day *t* (0 = transplant). Creatinine draws start at day 30, after early recovery, which is out of scope (PARAMETERS §1). Observed log-creatinine at draw *j*:

```
y_ij = log B_i                      personal stable baseline (lognormal; median 1.40 mg/dL)
     + beta_i * (t_ij - 30)/365     slow drift, beta_i ~ N(0, 0.05^2)
     + g_i(t_ij)                    rejection prodrome (event patients only)
     + c_i(t_ij)                    non-rejection excursions (all patients)
     + eps_ij,  eps_ij ~ N(0, sigma_w^2)    within-patient biological + analytical variation
creatinine_ij = round(exp(y_ij), 2);   eGFR_ij = CKD-EPI 2021(creatinine_ij, age_i, sex_i)
```

- **Prodrome:** `g_i(t) = log(1 + Delta_i) * clip((t - (E_i - L_i)) / L_i, 0, 1)` up to the event day E_i. Monitoring of a patient stops at their first event.
- **Excursions:** a Poisson number per patient (0.4 per patient-year). Each is a half-sine bump `log(1 + M) * sin(pi*u)` lasting 5–21 days, with median magnitude +20%. They deliberately overlap the rejection signal.
- **Tacrolimus:** each patient has an intra-patient variability `IPV_i`, drawn from the published IPV distribution [R11]. Troughs are drawn at 70% of creatinine visits as `target(t) × lognormal noise` with CV = IPV_i. Tacrolimus instability is a **risk factor** (high IPV ≥ 30% → relative risk 2.40 [R11]), *not* a pre-event signature. The old v1 generator had the arrow reversed (LEARNINGS §2).

### 2.2 Observation process

- **Schedule:** KDIGO 8.3 minimum [R9]. Weekly to day 90, every 14 d to 180, every 30 d to 365, with ±2 d jitter.
- **Missing draws:** MCAR at rate *m*.
- **Informative re-testing** (arm R only): after a draw ≥ 1.2 × the patient's baseline, add one extra draw 3–7 d later.
- **eGFR** is always derived from the observed creatinine and never independently noised.

### 2.3 Events

- **Development cohort:** exactly **K** events among **N** patients. Per-patient probabilities are `p_i = 1 − (1 − p0)^RR_i`, with p0 set so that mean(p_i) = K/N. The event indicators are resampled until they sum to K (exact conditional Bernoulli sampling).
- **Test cohort:** same p_i, unconditioned.
- **Event day E_i:** truncated exponential on days 60–365 (scale 100 d), so most events are early [R13].
- **Prodrome:** length L_i is lognormal (median 7/14/28 d) and the rise at diagnosis Δ_i is lognormal (median 0.15/0.30/0.50).
- **Subclinical fraction** (Δ = 0): 0 in core, 0.25 in arm S.

### 2.4 "True performance" cohort

For each scenario, one independent **test cohort of 50,000 patients** is drawn from the same mechanism and the same p_i, using a separate seed branch.

- Instance-level metrics use all event patients plus a 10% random sample of non-event patients, weighted ×10. This is unbiased for population metrics and keeps per-replicate prediction cost bounded.
- Precision of θ_true is about ±0.005 AUROC at 2.5% prevalence; its bootstrap SE is reported.
- The cohort is shared by all replicates of a scenario, so the error in θ_true is common to them. Its size is chosen so that this error stays below the Monte Carlo SE of the bias.

### 2.5 Scenario design

A full factorial (3⁶ × 4 × 4 cells) is infeasible. Instead: a core grid on the K axis, one-at-a-time (OAT) arms around the defaults at two rarity levels, an N arm, realism arms, and easy/hard brackets [R17].

| Block | Varies | K levels | Scenarios | n_sim each | Horizons |
|---|---|---|---|---|---|
| Core | – (all defaults, N = 200) | 5, 10, 20, 40 | 4 | **500** | 14, **30**, 60 |
| OAT: prodrome | median 7, 28 d | 5, 20 | 4 | 250 | 30 |
| OAT: signal | Δ 0.15, 0.50 | 5, 20 | 4 | 250 | 30 |
| OAT: noise | σ_w 0.05, 0.10 | 5, 20 | 4 | 250 | 30 |
| OAT: missingness | m 0, 0.30 | 5, 20 | 4 | 250 | 30 |
| OAT: frequency | sparse, intensive | 5, 20 | 4 | 250 | 30 |
| N arm (a) fixed events | N 100, 400, 1000 at K = 10 | 10 | 3 | 250 | 30 |
| N arm (b) fixed prevalence 5% | N 100, 400, 1000 → K 5, 20, 50 | – | 3 | 250 | 30 |
| Realism | IPV HR = 1; excursion rate 0.2, 0.8; re-testing on; subclinical 0.25 | 5, 20 | 10 | 250 | 30 |
| Brackets | all-easy / all-hard factor levels | 5, 10, 20, 40 | 8 | 250 | 30 |
| **Total** | | | **48** | **13,000 reps** | |

Seeds come from a `numpy.random.SeedSequence` tree: (scenario → replicate → component). Each replicate is reproducible on its own, and the test cohort comes from a disjoint branch.

---

## 3. Estimands (E)

For method *m*, metric φ, scenario *s* and replicate *r* (development cohort D_r):

- **θ_true(m, r):** φ of the *final* model, i.e. the full procedure including tuning applied to all of D_r. It is evaluated on the population, approximated by the test cohort. *This is what a study deploys.*
- **θ̄(m) = E_r[θ_true(m, r)]:** expected true performance of the procedure at this (N, K).
- **θ̂_v(m, r):** what internal-validation strategy *v* reports from D_r alone (§4.4).
- **Error:** Δ_v = θ̂_v − θ_true, so positive values mean optimism. Errors are also computed against θ̄.
- **Rank estimands:** the ordering of methods by θ_true(·, r) vs by θ̂_v(·, r).

Metrics φ are defined on two frames (§4.1):
- **Landmark frame:** AUROC and AUPRC (with prevalence), calibration slope, calibration-in-the-large and Brier/scaled Brier [R22–R25]. Calibration applies to probabilistic methods only.
- **Monitoring frame:** sensitivity, false-alarm episodes per patient-year, and lead time, at a pre-set false-alarm target and across the full trade-off (AMOC curves [R21]).

**Terminology (needs your sign-off).** The brief writes "optimism = apparent − true", meaning the *internal-validation estimate* minus true performance. In the prediction-model literature "apparent" means *resubstitution* (training-set) performance [R27, R28]. We will report both:
- "**apparent**" = resubstitution;
- "**estimated**" = split, CV, repeated CV or bootstrap;
- the error of each against θ_true.

---

## 4. Methods (M)

### 4.1 Prediction targets

**Landmark frame.** Weekly landmarks L from day 56 to 365 − H. The risk set is patients with no event by L. The label is 1 if the event falls in (L, L + H], with H = 14/30/60 (primary 30). Inputs use only observations with day ≤ L.

**Monitoring frame.** Each method scores at every creatinine draw ("check time") from the end of the baseline window to min(E, 365). An **alarm episode** begins when the score crosses its threshold; for CUSUM it is a crossing after a reset.
- **Study-style detection** (what a real study can compute): an alarm in [E − 30, E − 1].
- **True detection** (evaluation only): an alarm in [E − L_i − 7, E − 1], i.e. locked to the true prodrome. Earlier alarms are *prognosis, not detection* (LEARNINGS §3) and count as false alarms.
- **Lead time** = E − first alarm in the window.
- **False alarms per patient-year** = episodes outside windows per monitored patient-year.

### 4.2 Methods

| ID | Method | Definition |
|---|---|---|
| M0 | **Calendar-only** | Logistic regression of the label on log(L): risk from time since transplant, no biomarker information. This matches the old definitions (Part I: random forest on `landmark_day`; Part II: −landmark_day, unfitted; LEARNINGS §6), but is fitted inside the same splits and returns probabilities. Landmark frame only (it gives every patient the same score on a given day) |
| M1 | **Logistic regression** | L2 penalty. C ∈ {0.01, 0.1, 1, 10} tuned by inner 3-fold patient-grouped stratified CV on log-loss. In-fold median imputation + missingness indicators + standardisation. No class weights, because they destroy calibration (LEARNINGS §3.6) |
| M2 | **LightGBM** | Same features, native NaN handling. Grid: num_leaves {3, 7} × n_estimators {100, 300}; learning rate 0.05, min_child_samples 20, subsample/colsample 0.8, λ = 1. Inner 3-fold log-loss tuning; `n_jobs=1`, deterministic |
| M3 | **CUSUM** (digital-twin-inspired: each patient is their own reference) | See below |
| M4 | **Hybrid** | M1-style logistic regression on CUSUM-derived features (current S, max S over 30 d, latest z, alarms so far), log(L) and tacrolimus IPV features |
| M5 | *Optional, needs approval*: RCV clinical rule | Alarm when 2 consecutive draws exceed baseline by > 15% (the transplant RCV [R7]). A no-learning clinical comparator |

**CUSUM (M3) in detail:**
- Baseline: personal μ̂_i = mean log-creatinine of the first 3 draws on or after day 30.
- σ̂_w: pooled robust within-patient SD from successive differences across training patients. No labels are used.
- Residual: `z_ij = (y_ij − μ̂_i) / (σ̂_w · √(1 + 1/3))`.
- Statistic: `S_j = max(0, S_{j−1} + z_ij − k)` with k = 1.0, updated **only at observed draws**. The old version re-counted each draw every day (LEARNINGS §4).
- Threshold h: calibrated label-free on training data to 0.5 false alarms per patient-year. S resets after each alarm.
- Landmark-frame score = the non-reset S at the latest draw ≤ L. CUSUM has no calibration metrics because its score is not a probability.

**Features for M1/M2/M4** (computed at L from observations with day ≤ L):
- log(L);
- age, sex;
- latest log-creatinine; latest log-ratio to personal baseline; max log-ratio over 30 d; OLS slope over 30 d;
- number of draws in 30 d; days since last draw;
- tacrolimus CV over 90 d (needs ≥ 3 troughs); mean trough/target over 60 d;
- missingness indicators.

That is 13 features, a deliberately modest set, unlike the old 425.

### 4.3 Monitoring thresholds for ML

The threshold is set on the development cohort's **out-of-fold** scores to give the same 0.5 false alarms per patient-year target. The final model plus that threshold is then applied to the test cohort. Whether the false-alarm rate *transfers* is itself a reliability measure.

### 4.4 Internal-validation strategies (v)

| v | Strategy | Applies to | Reported estimate | CI as a typical study would report |
|---|---|---|---|---|
| V-app | Resubstitution (fit and evaluate on all of D_r) | all | φ on training data | – |
| V-split | One 70/30 patient-level split, stratified by event status; tune and fit on 70% | all | φ on the 30% | patient-cluster bootstrap (B = 1000) |
| V-cv | 5-fold patient-level CV, stratified, nested tuning | all | **pooled** out-of-fold φ (primary); mean of fold φ (secondary) | pooled: cluster bootstrap; fold-mean: t(4) interval |
| V-rcv | 5 × repeated 5-fold CV | M0, M1, M3, M4 (not M2, for cost) | mean over repeats | – |
| V-boot | Harrell optimism-corrected bootstrap, B = 100, all steps including tuning repeated [R28] | M0, M1 | apparent − mean optimism | – |

- For CUSUM, "fitting" = estimating σ̂_w and calibrating h. CV calibrates on training folds and evaluates on held-out folds.
- Undefined estimates (e.g. a split test set with no events, frequent at K = 5) are **counted and reported, never imputed**.
- For V-split we also record θ_true of the 70%-trained model, to separate estimation error from the loss of training data.

---

## 5. Performance measures (P)

For each scenario × method × metric × strategy, with Monte Carlo SEs (Morris et al. [R17], Table 6):

| Measure | Definition | MCSE |
|---|---|---|
| Bias (optimism) | mean_r(θ̂_v − θ_true) | SD/√n_sim |
| Relative bias | bias / θ̄ | delta method |
| Empirical SE ("seed variance") | SD_r(θ̂_v), also SD_r(θ_true) | EmpSE/√(2(n_sim − 1)) |
| RMSE | √mean(θ̂_v − θ_true)² | delta method on MSE |
| CI coverage | P(CI ∋ θ_true(r)); also ∋ θ̄ | √(c(1 − c)/n_sim) |
| CI width | mean width | SD/√n_sim |
| Misleading-claim rates | P(θ̂_v ≥ θ_true + 0.05) (false reassurance); P(θ̂_v ≤ θ_true − 0.05); P(lower CI > 0.5 \| θ_true < 0.55) | binomial |
| Ranking stability | P(estimated best = true best); mean Kendall τ between estimated and true ranks; winner distribution across seeds | binomial / bootstrap |
| Undefined rate | P(θ̂_v not computable) | binomial |
| Monitoring | the measures above applied to sensitivity, false alarms per patient-year and median lead; plus false-alarm transfer (target vs true) | as above |

**n_sim justification.** We expect SD(θ̂ − θ_true) ≈ 0.05–0.12 for AUROC, largest at K = 5.
- Core n_sim = 500 gives MCSE(bias) ≤ 0.0054 and MCSE(coverage near 95%) ≤ 1.0%.
- Arms (n_sim = 250) give ≤ 0.0076 and ≤ 1.4%.
- The pilot estimates these SDs. If SD > 0.12 at K = 5, that core cell goes to n_sim = 1000 (about +4% runtime).

---

## 6. Validation rules and leakage checks

These are enforced in code and pinned by tests:

1. **Patient-level splits only.** Every splitter asserts there is no patient overlap, and tests cover every strategy, fold and repeat.
2. **Temporal causality** for every scorer and the feature builder, at several cut-offs L:
   - (a) future *values* multiplied by 1000 → no feature or score at ≤ L moves;
   - (b) future *draws deleted* or *spurious future draws inserted* → nothing at ≤ L moves. The old gate only tested (a) (LEARNINGS §5.16);
   - (c) changing a future event day → no feature moves.
3. **Negative controls that must FAIL the gate:** a scorer that peeks at a post-L value, and one that counts future visits.
4. **Tuning and preprocessing inside training folds only.** Imputation, scaling, σ̂_w, h calibration and hyperparameter search receive training-fold data only. A sentinel test injects impossible values into test-fold rows and asserts the tuner's output is unchanged.
5. **Label-permutation null.** Permuting which patients are events (carrying their event days) must give a CV AUROC ≈ 0.5 and true AUROC ≈ 0.5. Permutation strength is checked so that a null that "doesn't permute" is caught. The old project's null failed exactly this way, twice (old `ARCHITECTURE.md` §12.8).
6. **Independent test cohort.** Disjoint seed branch and disjoint patient-ID namespace, both asserted.
7. **Exact K and determinism.** Every development cohort has exactly K events. The same config and seed give byte-identical results.
8. **Like-for-like comparisons.** All methods share the same splits within a replicate, and pooled vs fold-mean aggregation is never mixed. The old headline did mix them (LEARNINGS §3.2).

---

## 7. Synthetic data checks

**Fidelity** (plausibility against literature; a table per scenario with pass/flag):

| Check | Target | Source |
|---|---|---|
| F1 Within-patient CV of creatinine in excursion-free periods | 5–10% | [R4–R8] |
| F2 Draws per patient (d30–365) | ≈ KDIGO count (~21) × (1 − m) | [R9] |
| F3 Implied eGFR at baseline (CKD-EPI 2021) | plausible first-year range (flag only; assumption) | [R1] |
| F4 Tacrolimus IPV bins and trough levels | Benning 2026 bins / 8–10, 5–8, 4–6 ng/mL | [R11] |
| F5 Event incidence vs registry | 5–9% registry; design levels shown beside | [R2, R3] |
| F6 Event timing | majority early | [R13] |
| F7 Rise at diagnosis | mostly ≥ 20–25% at default | [R10] |
| F8 Non-event patients with a ≥ 20% transient rise | ~20–40% (assumption-based; flagged) | [R15, R16] |
| F9 eGFR recomputes exactly from observed creatinine | 100% | consistency |

**Utility** (fitness for the methodological question):
- U1 *Learnability*: models trained on N = 20,000 approach an oracle score that knows the true prodrome and IPV. Small-sample failure is then about data scarcity, not an impossible task.
- U2 *Known answers*: the permutation null gives ≈0.5; the oracle is the ceiling; CUSUM's false-alarm rate on fresh data matches its target.
- U3 *Parameter recovery*: σ̂_w recovers σ_w.
- U4 *Assumption sensitivity*: every unverified clinical assumption is varied in an arm, and conclusions are stated with that dependence.

**Distinguishability cannot be tested without real data, and the paper will say so.** If real data arrives:
1. Re-estimate the generator's parameters on the real cohort (σ_w, visit intervals, missingness, excursion rate, baseline distribution, event timing).
2. Run a classifier two-sample test / propensity-score pMSE [R20]. A classifier separates real from synthetic *patient trajectories* using trajectory summaries; an AUROC near 0.5 against a permutation null means they are indistinguishable on those summaries.
3. Compare marginal distributions (QQ plots and KS tests per summary).
4. Train on synthetic and test on real (TSTR) for the trajectory model.
5. Re-run the core grid with the recalibrated generator.

With ≤ 5 real events, the outcome-level comparison is itself underpowered. Distinguishability should therefore rest on the many *observations*, not on the few events.

---

## 8. Methodological references (all checked online during planning ✔)

R17–R21 are in PARAMETERS.md §5. Additional:
- [R22] Steyerberg EW, Vickers AJ, Cook NR, et al. Assessing the performance of prediction models: a framework for traditional and novel measures. *Epidemiology*. 2010;21(1):128–138.
- [R23] Van Calster B, McLernon DJ, van Smeden M, Wynants L, Steyerberg EW. Calibration: the Achilles heel of predictive analytics. *BMC Med*. 2019;17:230.
- [R24] Van Calster B, Nieboer D, Vergouwe Y, et al. A calibration hierarchy for risk models was defined: from utopia to empirical data. *J Clin Epidemiol*. 2016;74:167–176.
- [R25] Saito T, Rehmsmeier M. The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLoS One*. 2015;10(3):e0118432.
- [R26] Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement. *BMJ*. 2024;385:e078378.
- [R27] Steyerberg EW, Harrell FE Jr, Borsboom GJ, et al. Internal validation of predictive models: efficiency of some procedures for logistic regression analysis. *J Clin Epidemiol*. 2001;54(8):774–781.
- [R28] Harrell FE Jr, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat Med*. 1996;15(4):361–387.
- [R29] Riley RD, Ensor J, Snell KIE, et al. Calculating the sample size required for developing a clinical prediction model. *BMJ*. 2020;368:m441.
- [R30] Riley RD, Snell KIE, Ensor J, et al. Minimum sample size for developing a multivariable prediction model: Part II, binary and time-to-event outcomes. *Stat Med*. 2019;38(7):1276–1296.
- [R31] Collins GS, Ogundimu EO, Altman DG. Sample size considerations for the external validation of a multivariable prognostic model: a resampling study. *Stat Med*. 2016;35(2):214–226.
- [R32] Vergouwe Y, Steyerberg EW, Eijkemans MJ, Habbema JD. Substantial effective sample sizes were required for external validation studies of predictive logistic regression models. *J Clin Epidemiol*. 2005;58(5):475–483.
- [R33] van der Ploeg T, Austin PC, Steyerberg EW. Modern modelling techniques are data hungry. *BMC Med Res Methodol*. 2014;14:137.
- [R34] Riley RD, Collins GS. Stability of clinical prediction models developed using statistical or machine learning methods. *Biom J*. 2023;65(8):e2200302.
- [R35] Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics*. 2006;7:91.
- [R36] Parker BJ, Günter S, Bedo J. Stratification bias in low signal microarray studies. *BMC Bioinformatics*. 2007;8:326. (Relevant to the old AUROC 0.357: CV bias can be *pessimistic*.)
- [R37] Forman G, Scholz M. Apples-to-apples in cross-validation studies: pitfalls in classifier performance measurement. *ACM SIGKDD Explorations*. 2010;12(1):49–57.
- [R38] Kapoor S, Narayanan A. Leakage and the reproducibility crisis in machine-learning-based science. *Patterns*. 2023;4(9):100804.
- [R39] Wong A, Otles E, Donnelly JP, et al. External validation of a widely implemented proprietary sepsis prediction model in hospitalized patients. *JAMA Intern Med*. 2021;181(8):1065–1070. (Real-world internal-vs-external gap; motivation.)

---

## 9. Outputs mapped to the paper (Phase 4)

| Paper item | Content |
|---|---|
| Fig 1 | Optimism (bias ± MCSE) of AUROC and AUPRC vs K, by method × validation strategy |
| Fig 2 | Seed variance: internal estimates vs true performance across replicates, by K; empirical SE vs K |
| Fig 3 | Lead time vs false alarms per patient-year (AMOC), CUSUM vs ML: true curves plus the scatter of per-replicate internal estimates |
| Fig 4 | Horizon sensitivity (14/30/60 d): true AUROC and optimism |
| Fig 5 | Ranking instability: winner frequency by K; correct-winner rate |
| Fig 6 | CI coverage and width vs K |
| Tables | Scenario definitions; parameters (from PARAMETERS.md); fidelity checks; main results with MCSE; OAT sensitivity summary |
| RESULTS.md | Findings with numbers, all qualified "under these synthetic conditions", plus the draft validation checklist |

---

## 10. Implementation plan (Phase 3, after approval)

**Layout:**
```
rare_event_stress_test/
  requirements.txt     pinned to the versions already in ../.venv311
                       (numpy 2.4.6, pandas 2.3.3, scipy 1.17.1, scikit-learn 1.9.0,
                       lightgbm 4.7.0, pyarrow 25.0.0, PyYAML 6.0.3, matplotlib 3.11.1,
                       joblib 1.5.3, pytest 9.1.1); no new installs
  configs/             base.yaml (defaults = PARAMETERS.md), grid.yaml (the 48 scenarios),
                       pilot.yaml, smoke.yaml
  src/restest/         generator, observation, features, cusum, models, validation,
                       metrics (weighted AUROC/AUPRC/calibration, cluster bootstrap),
                       monitoring, runner, grid, report
  scripts/             run_scenario.py, run_grid.py, make_report.py
  tests/
  results/             one file per (scenario, replicate); aggregates; figures; tables
  notes/               LEARNINGS.md, PLAN.md, PARAMETERS.md
```

**Commands:**
- one scenario: `python scripts/run_scenario.py --config configs/base.yaml --scenario core_K5 --reps 500`
- full grid: `python scripts/run_grid.py --grid configs/grid.yaml --workers 14`

The grid is resumable and skips completed replicates.

**Testing, end to end (as you asked).** Everything is run, and the results are reported verbatim with the pilot:
1. **Unit tests:**
   - generator: exact K; prodrome start, length and magnitude; missing-draw rate within binomial tolerance; schedule matches KDIGO; IPV bins; eGFR recompute; determinism;
   - CUSUM: false-alarm rate on null data matches the target within Monte Carlo error; detection delay for a known step change; reset logic; updates only at draws; causal;
   - splitting: no patient overlap; stratification; every patient tested exactly once per CV repeat;
   - metrics: weighted AUROC/AUPRC equal sklearn on replicated rows; calibration slope/intercept on known data; the bootstrap resamples patients;
   - leakage: value + timing + event perturbations for every scorer, with negative controls that must fail;
   - tuning sentinel.
2. **End-to-end test:** a tiny config (`smoke.yaml`: N = 60, K = 5, N_test = 2,000, 2 replicates) runs generate → features → all methods → all validation strategies → truth on the test cohort → metrics → per-replicate files → aggregation → one table and one figure. It asserts the outputs exist, the schema is valid, values are in range, and two runs are byte-identical.
3. **CLI smoke tests** for both commands.
4. **Pilot** at real size: core K = 5 and K = 40, plus the 7-day prodrome arm at K = 5; 50 replicates each.
   - Sanity checks: fidelity table, permutation null, oracle ceiling, CUSUM false-alarm transfer, estimates in plausible ranges, per-replicate timing → final runtime.
   - SD estimates → final n_sim.
   - **Report back before the full grid.**

---

## 11. Compute budget and runtime estimate (full grid)

**Measured component costs** (`bench_costs.py` in the session scratchpad, single-thread, this laptop: AMD Ryzen 7 7735HS, 8 cores / 16 threads, 63 GB RAM):
- LR fit: 5 ms (6.7k rows), 10 ms (27k rows).
- LightGBM fit: 43 ms (100 trees, 3 leaves) to 254 ms (300 trees, 15 leaves) at 6.7k rows; ~3–4× at 27k rows.
- LightGBM prediction: 5.6 s per 840k rows.
- Patient-cluster bootstrap of AUROC (B = 1000, 8.4k rows): 0.18 s.

**Per-replicate estimate (N = 200, primary horizon):**

| Component | Time |
|---|---|
| LR including bootstrap optimism (132 tuning runs × 65 ms) | ≈ 8.6 s |
| LightGBM: 7 tuning runs of 13 fits | ≈ 6.2 s |
| Hybrid | ≈ 2.1 s |
| CUSUM calibration | ≈ 0.6 s |
| Bootstrap CIs | ≈ 5.4 s |
| Test-cohort scoring | ≈ 5.5 s |
| Generation + features | ≈ 0.7 s |
| **Total** | **≈ 30 s** |

Core replicates add two more horizons with reduced validation, ≈ +26 s, so **≈ 56 s**. N scales roughly linearly: N = 100 ≈ 17 s, 400 ≈ 55 s, 1000 ≈ 130 s.

**Total compute:**

| Block | Calculation | Seconds |
|---|---|---|
| Core | 2,000 × 56 s | 112,000 |
| OAT | 5,000 × 30 s | 150,000 |
| N arm | | 101,000 |
| Realism | 2,500 × 30 s | 75,000 |
| Brackets | 2,000 × 30 s | 60,000 |
| **Total** | | **≈ 498,000 s ≈ 138 single-thread hours** |

With 14 worker processes on 8 physical cores (≈ 10 effective workers), plus ≈ 1 h of test-cohort generation:

**≈ 15 h wall-clock (plausible range 10–22 h).** This is an overnight-plus run, resumable in chunks.

**Levers (each saves 10–30%):**
- n_sim 200 in the arms;
- drop the 8 bracket scenarios;
- B = 50 for bootstrap optimism;
- 14-day instead of weekly landmarks.

The **lean variant** uses the first three: ≈ 10 h. The pilot (150 replicates) takes ≈ 10–15 min and replaces these estimates with measured ones.

---

## 12. Decisions needing your sign-off, and known limitations

**Decisions:**
1. **"Apparent" terminology** (§3): report resubstitution ("apparent") and internal-validation ("estimated") errors separately?
2. **Scope:** monitoring from day 30, events in days 60–365. Early post-operative rejection (often found through delayed function) is out of scope.
3. **Tacrolimus IPV as a risk factor** (HR 2.4), not a pre-event signature. This departs from the old brief's "instability increases before rejection", which has the causal arrow backwards relative to the literature.
4. **Optional M5** RCV clinical rule: include or not?
5. **Two detection windows** (study-style 30 d vs true prodrome-locked) to expose lead-time optimism. OK?
6. **Compute:** full (≈15 h) or lean (≈10 h)?

**Limitations to state in the paper:**
- The event day is exogenous: the clinician's reaction to rising creatinine is not modelled. This avoids the circular labels of the old v2 generator but simplifies reality.
- Not modelled: delayed graft function, early recovery, censoring/dropout, multiple rejection episodes, other biomarkers (UPCR, donor-specific antibodies, donor-derived cell-free DNA).
- Several clinical inputs are unverified assumptions (prodrome length and shape, excursion rate and size, subclinical share, baseline distribution). They are varied in arms; conclusions are conditional on them.
- Every result describes validation behaviour **under these synthetic conditions**, not the accuracy of any method in real patients.
