# LEARNINGS — the old `digital_twin_kidney/` implementation

Phase 1 deliverable (read-only review). Nothing in `digital_twin_kidney/` was modified: git status there is clean, and the verification scripts ran from a scratch directory. They only read the stored artifacts. All numbers below come from the old code, its stored results, or those read-only re-computations. **Everything in the old project is synthetic; no number here describes real patients.**

---

## 1. What the old pipeline does, end to end

The project has two parts that share a repository but not a design.

### Part I: tabular benchmark and "digital twin" (commit `6794bf3`)

| Step | File | What it does |
|---|---|---|
| Layer 0: generate | `scripts/00_generate_cohort.py` → `src/dtk/synth/{patient,biomarkers,rejection,visits,generate}.py`, `configs/data.yaml` | 200 patients and 365 days. Three latent AR(1) states (graft health, immune activation, exposure adequacy) drive a daily hazard. The hazard is rescaled so that ≥50 events (25%) occur. A "signature" is painted on in the 21 days before each event: creatinine +45%, tacrolimus CV +0.18, trough −1.5, UPCR +60%. Non-rejectors get "confounder" creatinine bumps. |
| Layer 1: hospital extract | `01_render_extract.py` → `synth/extract.py`, `synth/dirt.py`, `configs/extract.yaml` | Renders 8 messy CSVs: mixed units, local lab names, narrative pathology (the label lives only in prose), MDRD→CKD-EPI switch at an LIS migration, dirt injection. |
| Layer 2: ETL | `02_run_etl.py` → `src/dtk/etl/*`, `configs/etl.yaml` | Recovers a curated cohort: 192 patients, 47 of 50 rejections, 44 of 51 baseline features, 6.6% lab row loss. |
| Landmarks and features | `src/dtk/data/{landmark,features,missing,splits}.py`, `configs/{benchmark,features}.yaml` | Monthly landmarks 30–270, 30-day horizon, require-event-free risk set. 27 window features × 6 analytes + baseline → **425 model features** (after one-hot). |
| Stage 1 benchmark | `03_run_benchmark.py` → `src/dtk/benchmark/*` | Nested 5×5 grouped CV; LR (elastic net) and LightGBM, `class_weight="balanced"`; random search of 12 configs selected on inner AUPRC; permutation null; calendar-only baseline. (TabPFN, SVM and MLP were configured but never run.) |
| Stage 2 twin | `04_train_twin.py`, `07_twin_seed_spread.py` → `src/dtk/twin/*`, `configs/twin.yaml` | Neural-ODE latent model with a Student-t emission and a discrete-time survival head. Unstratified 124/28/40 split, 5 init seeds, "re-anchored" forecast versions. |
| Evaluation and API | `05_evaluate.py`, `06_serve_api.py`, `src/dtk/eval/*`, `src/dtk/api/*` | Horizon sweep, calibration, lead time vs alarm burden; FastAPI contract for `dt_frontend`. |

### Part II: "synthetic pretraining program" (commits `ad269f0` → `a48672a`)

| Phase | Files | What it does |
|---|---|---|
| 0 | `scripts/08_divergence_detector.py`, `src/dtk/eval/harness.py`, `tests/test_no_future_leakage.py` | Causal (LOCF) personal-baseline "flag" detector: AUROC 0.701 (the earlier 0.858 was interpolation leakage). Single evaluation harness: landmarks 75–195, 30-day horizon, pooled AUROC, patient-cluster bootstrap, paired deltas, future-perturbation gate. |
| 1 | `src/dtk/synth/mechsim.py`, `configs/data_v2.yaml`, `configs/variants/*.yaml`, `scripts/09,10` | Mechanistic generator v2: graft function → lagged creatinine; episodes with a lognormal prodrome; insults; tacrolimus PK with adherence and titration; a **clinician loop** that decides visits and biopsies from *observed* creatinine; the label is the biopsy day. Variants V1–V5 plus SHIFTED; 5,000-patient cohorts at ~25% detected rate. |
| 2 | `src/dtk/bakeoff/*`, `scripts/11,12` | 300 runs: GRU-D, ODE-RNN and mTAN × 4 loss recipes × V1–V5 × 5 seeds, on 5,000 patients (~1,250 events). Winner: `grud_R3`. |
| 3 | `scripts/13_scaling.py` | Training size 1k → 100k, scored on **one fixed external 8,000-patient cohort**. Saturates at 3,000 patients. |
| 4 | `scripts/14_pretrain.py`, `14_rehearsal.py`, `finetune_real.py`, `15_mve_report.py` | 160-patient SHIFTED cohorts with exactly 10/20/30/50 events (found by seed search), 5 replicates each. Adapting a pretrained model; "minimum viable events" N_val* > 50. |
| Reanalysis and audit | `scripts/16–22`, `check_manifest.py`, `make_figures.py`, `results/MANIFEST.md` | AUPRC co-primary, daily lead/"detectability ceiling", eligibility restatement, calibration, era sensitivity, a traceability manifest. |

---

## 2. Biomarkers and clinical parameters, and where each value came from

**Verdict:** apart from a few textbook constants, *no clinical parameter in either generator cites a source.* Values were set by assumption and then tuned so that downstream behaviour looked right (event rate, a "flag AUROC in a sane band 0.60–0.85", emergent-property tests). The 25% event rate came from the original brief ("50+ rejection cases"), not the literature. Recent US registry data put first-year acute rejection at about 5–9% (see §7).

| Quantity | v1 (`data.yaml`) | v2 (`data_v2.yaml`) | Provenance |
|---|---|---|---|
| Creatinine → eGFR | CKD-EPI 2021 race-free (`synth/biomarkers.py:31`) | same (`mechsim.py:95`) | Standard equation (Inker et al., NEJM 2021). **ARCHITECTURE.md cites Levey 2009, which is the wrong equation.** |
| MDRD (site eGFR before migration) | 175·Scr^-1.154·age^-0.203·0.742F (`synth/extract.py:30`) | – | Standard IDMS-MDRD; uncited |
| Unit factors (88.4, 8.84, 18.016, Myfortic 720≈MMF 1000) | `etl/units.py`, `etl.yaml` | `data/adapter.py` | Standard conversions; uncited |
| Event rate | 25% (≥50/200) | 25% detected | Brief, not literature; `data.yaml:11` comment "real BPAR 10–15%" is uncited |
| Prodrome | 21 d, linear ramp | lognormal median 21 d, σ 0.35 (V4 10 d; SHIFTED 15 d) | Assumption |
| Creatinine rise at event | +45% | emergent (damage_rate 0.018 × immune activation) | Assumption |
| eGFR decline | "30%" (but derived from creatinine) | derived | – |
| Tacrolimus | CV +0.18 and trough −1.5 ng/mL *before* events (signature) | PK model: clearance lognormal 0.35, day CV 0.16, adherence Beta mixes, white-coat 0.78, titration rules; 14-d EMA deficit raises hazard (β 4.0) | Assumption. In v1 the direction is reversed: rejection *causes* instability, whereas the literature treats instability as a *risk factor*. |
| Lab noise | creatinine CV 5%, eGFR CV 4% (independent!), tacrolimus 5% | assay CV 5% | v1 comment says "LC-MS/MS 4–6%", uncited |
| Visit schedule | q3d → weekly → q14d → q30d | same, plus reactive visits | Roughly KDIGO 8.3, but uncited |
| Missingness | base 8% + per-analyte offsets; extra visits when **true** creatinine rises | per-analyte 1.6%–53% | Assumption |
| Confounders | CMV 18%/BK 12%/CNI 15%/dehydration 20%; +18–30% creatinine | annual rates 0.18/0.12/0.30 + emergent CNI toxicity | Assumption |
| Hazard coefficients, latent AR(1), baseline covariate distributions (age N(50,13), 60% male, donor, DGF logit, PRA, DSA, HLA pools, ABO frequencies, induction) | `patient.py`, `rejection.py` | reused | Assumption |
| Competing events | graft loss 3%, death 2%, LTFU 6% | same | Assumption |
| Clinician trigger | – | ≥1.25× recent best and ≥1.3 mg/dL, 2 consecutive draws; biopsy sensitivity 0.95; protocol biopsies at 90/365 d | Assumption |

---

## 3. Why the old result was negative: the specifics

The headline (RESULTS §1) was "LightGBM AUROC 0.531 < calendar-only 0.558; physiology contributes −0.027". I re-scored it from the stored artifacts (`results/benchmark_results.json`, `results/landmark_table.parquet`) and checked the v1 data. The negative result has several stacked causes. In order of importance:

1. **Too few events, and the reported ordering is noise.** 28 positive instances from 28 patients, 1,367 instances, 176 patients; 5–6 events per outer fold. Per-fold LightGBM AUROC ranged 0.41–0.67. **Like-for-like, on the same split with pooled out-of-fold AUROC:** LightGBM 0.536 [95% patient-bootstrap CI 0.42, 0.65] vs calendar 0.570 [0.46, 0.67]. The paired difference is **−0.034, 95% CI [−0.18, +0.12]**. "Below calendar" is therefore not a demonstrated difference: nothing is distinguishable from anything, including chance. An *unfitted* calendar score (−landmark_day) scores 0.581, higher than the fitted one, so even a one-feature model loses AUROC to estimation noise at 28 events.
2. **An apples-to-oranges headline comparison.** `calendar_only_baseline()` (`benchmark/train.py:152`) uses its own split (`random_state=0`) and *pooled* OOF AUROC. The models use the nested split (seed 20260801) and report the *mean of fold AUROCs* (`evaluate.py:150`). Neither number carries a paired CI.
3. **The design made half the events invisible at prediction time.** Event attrition: 50 generated → 47 recovered by ETL → **28 evaluable**. 14 events occur by day 30 (before the first landmark) and 4 after day 300 (beyond the last window). For the 28 positives, the 21-day prodrome had run a median of only **6 days** before the landmark (IQR 0–14). **36% had not started**, and **50% had no creatinine draw inside the visible prodrome**: monthly landmarks + 30-day horizon + 21-day prodrome + monthly sampling after day 180. Half the positives carried no observable signal at the moment of prediction.
4. **Dimensionality and selection noise.** 425 features against 28 events (~0.07 events per feature). Random-search tuning selected on inner-fold AUPRC with ~4 events per inner fold; chosen hyperparameters changed wholesale between folds (LR `C` from 0.01 to 10, `l1_ratio` 0–1). Of the 24 "rejection & histopathology" features advertised, none exist in the matrix: no Banff or DSA columns are built, and the 5 prior-rejection features are constant zero under the event-free risk set and get dropped.
5. **The signal existed but was mostly unobservable.** An oracle using the *true* daily hazard reaches AUROC **0.746** on the same landmark table, and an oracle using noise-free daily creatinine reaches **0.760**. The biggest hazard driver (immune activation, β 3.0) has no observable proxy, and DSA (β 0.9) is removed by the ETL as "requires explicit request".
6. **Calibration was broken by design.** `class_weight="balanced"` gives LR Brier 0.160 vs no-skill 0.020, and LightGBM 0.0232 vs 0.0201.
7. **The calendar effect is a design artefact.** Prevalence falls from 4.0% at day 30 to 0% at day 270 because rejectors leave the risk set and the hazard is ×2.5 for 90 days. `landmark_day` is itself a feature of the full models.

**The twin (Stage 2) was never evaluated as a longitudinal monitor.** `05_evaluate.py:96` and `07_twin_seed_spread.py:63` score `versions[0]`, the day-0 forecast from *baseline covariates only*. The re-anchored, observation-conditioned versions are generated but never scored. It was also scored on 40 test patients (3–12 events) from an unstratified split fixed across seeds, so the seed spread omits split variance. Its "lead times" of 111–163 days (`evaluation.json`) are prognosis from baseline covariates, not warning.

**Part II reached the same wall from the other side.** At 10 events in 160-patient cohorts, the *fixed* pretrained model M0 (no training on those cohorts) scored AUROC **0.72–0.96** across 5 replicates on 3–6 positive windows, and the flag scored 0.53–0.86. That spread is pure validation noise for one unchanging model, which is direct prior evidence for the new paper's thesis. Part II never measured true performance on a large SHIFTED cohort, so it could not quantify optimism. `13_scaling.py` *did* use a large external cohort, and that pattern should be reused.

---

## 4. Reuse, fix, drop

**Reuse (re-implement in the new package, don't import across folders):**
- CKD-EPI 2021, with the correct citation.
- Patient-cluster and paired cluster bootstrap; patient-level stratified k-fold/holdout (`eval/harness.py:229–340`).
- The future-perturbation gate idea with a negative control that must fail (`tests/test_no_future_leakage.py`).
- `summarize_seeds` "≥5 seeds" discipline.
- Write-every-run-as-JSON plus generated-not-typed reports and the manifest idea.
- A fixed large external cohort for "true" performance (`13_scaling.py`).
- Alarm episodes rather than patients (`earlywarning.alarm_burden`), the sustained-alarm rule, and the oracle "detectability ceiling" idea (`18_lead_ceiling.py`).
- The visit-schedule shape (matches KDIGO 8.3).

**Fix before any reuse:**
- **CUSUM** (`08_divergence_detector.py:171`). It accumulates a *daily LOCF* series, so each lab counts once per day until the next draw: one monthly draw counts 30 times. Its in-control increment (one-sided clipped z's ≈0.4 + tacrolimus term ≈0.25) exceeds k=0.5, so it drifts upward for everyone. It never resets, and the baseline SD is the 5% floor on a MAD of an *interpolated* 21-day window. Hence AUROC 0.526. The new CUSUM must be observation-indexed on standardized log-creatinine residuals, with an in-control mean below k, reset after alarm, and h calibrated on training data to a target false-alarm rate.
- **Lead time and false alarms** (`eval/earlywarning.py:20–83`). Any alarm at any distance before the event counts as "lead", and only post-event alarms in rejectors count as false. A detection window is needed.
- **Calendar baseline:** same split, same aggregation, fitted on training folds, probability output.
- **Leakage gate:** add *timing* perturbation (delete or insert future observations), not only ×1000 values (`harness.py:562`).
- **Event-count control:** draw exact K directly, not by seed search (`14_rehearsal.py:61`).
- **Calibration:** no class weighting; report slope, intercept and Brier.

**Drop for this paper** (keep in the old folder for a future real-data phase): Layer 1/2 extract + ETL; the 98-feature STCS mirror; HLA/Banff/pathology text; the neural-ODE twin, re-anchoring and API/frontend contract; the GRU-D/ODE-RNN/mTAN bake-off, pretraining and fine-tuning; counterfactual what-if; SHAP-vs-truth. Also drop v2's clinician loop that *generates labels from observed creatinine*. There the label is partly a deterministic function of the monitored series (`mechsim.py:426–445`), so models learn to anticipate the clinician's rule; RESULTS §14 finds "the alarm precedes the label, never the biology".

---

## 5. Bugs and methodological problems (including ones unrelated to the new direction)

1. v1 eGFR gets *independent* noise from creatinine (`synth/generate.py:101` via `biomarkers.apply_noise_and_rounding`). Only **13.1%** of stored v1 eGFR values recompute from observed creatinine, and 48% are >5% off. This contradicts the "rule that cannot be broken". The Phase 0 flag averages two independently noised copies of one signal.
2. v1 second dropout draw (`generate.py:93`) truncates observations, but rejections after it are still recorded. **2 rejections are dated after `last_day`** (P0075: 251 vs 128; P0144: 261 vs 243).
3. v1 "MNAR" extra visits are triggered by the **true** creatinine (`synth/visits.py:52`): an oracle-informed observation process.
4. v1 `signal_strength` also scales confounder bumps (`biomarkers.py:115`), so the advertised difficulty sweep never changes signal-to-confounder separability.
5. v1 UPCR signature is a step ×1.6 from event−21 to end of follow-up (`biomarkers.py:169`), not a prodrome.
6. Protocol biopsy at day 365 never fires in v1 or v2 (`generate.py:132`, `mechsim.py:481`: `t < 365`).
7. `data_v2.yaml: baseline_memory: 3 # median of last 3` is never read; the code uses the **min of the last 5** (`mechsim.py:427`). `make_figures.py` F5 draws the trigger with the config's description, so the figure misstates the generator's rule.
8. `test_signal_is_not_trivially_separable` (`tests/test_synth_consistency.py:156`) is vacuous: whole-series max/min > 1.3 holds for **100%** of non-rejectors because of the post-transplant fall from ~7 mg/dL. Restricted to day ≥60 it is 32.7%.
9. Stubs presented as active guards: `dirt.assert_dirt_independent_of_outcome`, `pathology.assert_specimen_before_report` / `parse_all`, `results.detect_decimal_slips`, all of `synth/schema.py` and `config.py` raise `NotImplementedError`. The specimen-after-report check only warns (`etl/pipeline.py:216`), and 10× decimal slips (1.42→14.2) pass the [0.2, 20] range into curated data.
10. `etl.yaml → units.magnitude_rules` is never read (bands are hardcoded in `etl/units.py:84`).
11. 2,022 pre-transplant draws (days −51…−1) sit in the curated observation stream and feed 90/180-day windows and `delta_from_first` (`etl/assemble.py:221`).
12. Horizon sweep: AUROC **0.357 at 90 d** is well *below* chance, which absence of signal cannot explain. It is consistent with stratified-CV pessimism in low-signal data, and was never diagnosed (`scripts/05_evaluate.py:178`). Note for the new paper: internal-validation bias can be negative too.
13. `twin/counterfactual.compare_branches` "bootstrap" never uses its resample index `idx` (`counterfactual.py:76`), so the CI is the point difference plus noise.
14. Twin evaluation scores only `versions[0]` (see §3); its split is unstratified and fixed across seeds (`04_train_twin.py:113`).
15. `harness.landmark_instances` labels in-window censored patients as negatives (`harness.py:112`), whereas Part I censored them. The two parts use different estimands.
16. Future-perturbation gate perturbs values only, not observation timing (`harness.py:562`). A scorer reading future visit density would pass.
17. `benchmark.yaml` has duplicated keys (lines 52–59), a stale "peaks at the lead time" comment (retracted in RESULTS §2; also still in ARCHITECTURE §12.1), and `twin.yaml` says its 90-day horizon "matches benchmark.yaml" (which uses 30).
18. Doc drift: `DIVERGENCE_TWIN_explained.md` still advertises the void leaky AUROC 0.86 and its early-warning table. `dynamics.py` says the default is `gru_d` while config and RESULTS say `neural_ode`. The "GRU-D" in `twin/dynamics.py` is a plain GRU cell. README names `04_serve_api.py` (it is `06`). MANIFEST row 10.29 cites a non-existent `tests/test_mechsim_emergent.py` (the tests are in `test_generator_v2.py`), and row 15.04 calls the grud_R1/V1 example the "weakest" delta (`report.md` says odernn_R2a/V2). The API schema exposes `had_rejection` while the route withholds it.
19. Part II eligibility gate (median delta > 0) passed 12/12 cells, so it selected nothing (acknowledged in RESULTS §15.1). The scaling study used 5,000-patient-scale data, not the small-data regime.

---

## 6. Answers to the brief's specific checks

- **Calendar-only baseline in the old code:** defined twice. Part I uses a random forest on `landmark_day` alone (fitted); Part II uses `score = −landmark_day` (unfitted). Both are "risk from time since transplant only", consistent with the brief's fallback, so the new study keeps that definition but fits it as a probability model inside the same splits.
- **Conflicts with the brief:** none blocking. One interpretation point needs your call. The brief defines "optimism = apparent minus true", where "apparent" means the internal-validation estimate. In the Harrell/Steyerberg literature "apparent" means resubstitution performance. PLAN.md should name both.

---

## 7. Carry-forward for Phase 2 (sources found during planning; ✔ = verified online this session)

- ✔ KDIGO 2009 (Kasiske BL, Zeier MG, Chapman JR, et al.; summary in *Kidney International*; full guideline *Am J Transplant* 2009;9 Suppl 3, PMID 19845597):
  - 8.3: creatinine at least daily ×7 d, 2–3×/week weeks 2–4, weekly months 2–3, every 2 weeks months 4–6, monthly months 7–12, every 2–3 months thereafter.
  - 9.1: biopsy for "persistent, unexplained increase in serum creatinine" (no numeric threshold).
  - 5.1: CNI levels at least whenever kidney function declines.
  - 6.2: treat subclinical/borderline rejection.
  - Kidney Int vol/pages still to verify.
- ✔ OPTN/SRTR ADR Kidney:
  - 2020 ADR (Lentine KL et al., Am J Transplant 2022;22 Suppl 2:21–136, doi:10.1111/ajt.16982): **6.8%** acute rejection by 1 year (2018–19 adults); 9.1% at age 18–34, 5.9% at ≥65 (via search excerpt of the full text).
  - 2021–2023 transplants (search excerpts): 18–34 y 7.4–8.8%, older 5.1–5.4%.
  - DGF 26.3% (2022 ADR, AJT 2024;24(2S1):S19–S118) and 26.1% (2023 ADR, AJT 2025;25(2S1):S22–S137).
- ✔ Creatinine biological variation:
  - EuBIVAS (Carobene A et al., Clin Chem 2017;63:1527–36): CVI 4.4% enzymatic / 4.7% picrate; CVA 1.1% / 4.4%.
  - Meta-analysis CVI 5.2% (PMC9583397; authors to verify).
  - Bandaranayake 2007 (CCLM 45:1237–9): 6.1%.
  - Transplant recipients: Ozturk OG et al. (J Clin Lab Anal 2013;27:438–43) report RCV 14.5%, with within-subject variation higher than in healthy people. The Biosca thesis (UAB 2002) found RCV 18.1% best for flagging rejection or complications. Biosca C et al. (Clin Chim Acta 2006;368:188–91) gives no numbers in the abstract.
- ✔ Tacrolimus IPV (Benning L et al., Front Immunol 2026;17:1739104):
  - IPV ≥30% → rejection HR 2.40 (1.25–4.60).
  - IPV distribution: <10% 14.1%, 10–19% 32.2%, 20–29% 26.4%, 30–49% 18.6%, ≥50% 8.7%.
  - Targets: 8–10 ng/mL weeks 1–6, 5–8 to month 6, 4–6 after.
- ✔ Rejection timing (Lee J et al., J Clin Med 2026;15:5336): 294 of 2,470 rejected (11.9%); 253 within 6 months, 10 at 6–12 months, 31 after 12 months.
- ✔ Hospitalised AKI 11.6% in 27,232 transplant recipients (Mehrotra A et al., Am J Kidney Dis 2012; vol/pages to verify).
- ✔ BK virus nephropathy in 1–15% (Hirsch HH, Randhawa PS; AST-IDCOP, Clin Transplant 2019;33:e13528).
- Superseded by Phase 2. The full, current verification status of every source (clinical and methodological) is in `PARAMETERS.md` §5 and `PLAN.md` §8. Two clinical inputs are still only partly sourced:
  - the creatinine rise at clinical rejection (search excerpts only);
  - subclinical-rejection prevalence (search excerpts only).
  Prodrome length and the non-rejection excursion rate remain explicit ASSUMPTIONS, varied in sensitivity arms.
- Runtime: measured component costs and the full-grid estimate (≈15 h on this laptop, plausible 10–22 h) are in `PLAN.md` §11.
