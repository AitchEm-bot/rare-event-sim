# PARAMETERS — every number the generator and analysis use, with its provenance

Status labels:
- **SOURCED**: value taken from a cited source.
- **RANGE-SOURCED**: the literature gives a range; our default is a choice inside it.
- **ASSUMPTION**: no source found. The value is ours, chosen for plausibility, and it is varied in a sensitivity arm wherever it could drive conclusions.
- **DESIGN CHOICE**: a study-design setting, not a clinical claim.

Verification marks on references (§5): ✔ = bibliographic details checked online during planning (PubMed/Europe PMC, publisher, or the document itself); ◐ = the statement came from a search excerpt of the full text and the exact figure/table needs confirming before the manuscript cites it.

Nothing here makes the synthetic cohort a model of any real centre. The numbers set up a *plausible* monitoring problem so that validation behaviour can be studied.

---

## 1. Scope constants

| Parameter | Value | Status | Notes |
|---|---|---|---|
| Follow-up | day 0–365 post-transplant | DESIGN CHOICE | First year, as in the old project |
| Monitoring start (first simulated draw) | day 30 | DESIGN CHOICE | Early post-operative recovery and delayed graft function (DGF, 26.1–26.3% of adult recipients [R2, R3] ✔) are **not simulated**; the study covers the post-stabilisation phase |
| Event window | first rejection in days 60–365 | DESIGN CHOICE | Early (<60 d) rejections are out of scope (stated limitation). K counts events inside this window |
| Personal baseline | mean log-creatinine of the first n_b = 3 draws on or after day 30 | DESIGN CHOICE | Used by the CUSUM and by "relative to baseline" features |
| Event definition | diagnosis day of first acute rejection (biopsy-proven in the clinical analogue) | DESIGN CHOICE | Exogenous to the observation process. This avoids v2's circular "label = clinician rule on the monitored series" (LEARNINGS §4) |

## 2. Data-generating parameters

### 2.1 Patients

| Parameter | Default | Levels | Status | Source / rationale |
|---|---|---|---|---|
| Recipient age | N(52, 13²), truncated 18–80 | – | ASSUMPTION | Only enters eGFR. Old generator used N(50, 13) (also unsourced) |
| Male fraction | 0.62 | – | ASSUMPTION | Only enters eGFR |
| Stable creatinine baseline B_i | log B ~ N(log 1.40, 0.25²), truncated 0.7–3.0 mg/dL | – | ASSUMPTION | Checked for plausibility in fidelity check F3 (implied eGFR). No first-year eGFR distribution was verified this session |
| Slow drift of log-creatinine | slope ~ N(0, 0.05²) per year | – | ASSUMPTION | Makes the "own baseline" non-stationary, which a fixed-baseline CUSUM must survive |
| eGFR | CKD-EPI 2021 race-free, from *observed* creatinine, age, sex | – | SOURCED [R1] ✔ | Derived quantity only; never given its own noise (fixes old v1 bug, LEARNINGS §5.1) |

### 2.2 Measurement process

| Parameter | Default | Levels | Status | Source / rationale |
|---|---|---|---|---|
| Within-patient total variability of creatinine σ_w (biological + analytical, log scale, iid) | **0.07** (≈7% CV) | 0.05, 0.07, 0.10 | RANGE-SOURCED | Healthy within-subject CV (CVI): 4.4% enzymatic / 4.7% picrate [R4] ✔; 5.2% (meta-analysis) [R5] ✔; 6.1% [R6] ✔. Analytical CV: 1.1% enzymatic / 4.4% picrate [R4] ✔. In transplant recipients within-subject variation is higher than in healthy people, with RCV 14.5% [R7] ✔; an RCV of 18.1% (85% probability) best flagged rejection or complications [R8] ◐. Implied total CV ≈ 5–9%; 0.05/0.10 bracket it |
| Reporting precision | 0.01 mg/dL | – | DESIGN CHOICE | Common reporting convention |
| Visit schedule ("follow-up frequency") | **KDIGO**: weekly d30–90, every 14 d d91–180, every 30 d d181–365 | **intensive**: intervals halved (3–4 d / 7 d / 14 d); **sparse**: intervals doubled (14 d / 28 d / 60 d) | KDIGO = SOURCED [R9] ✔; intensive/sparse = ASSUMPTION | KDIGO 8.3: serum creatinine at least daily ×7 d, 2–3/week weeks 2–4, weekly months 2–3, every 2 weeks months 4–6, monthly months 7–12. KDIGO says "at least", so intensive is plausible; sparse represents missed or remote follow-up |
| Visit jitter | uniform ±2 days, min 2 days between draws | – | ASSUMPTION | |
| Missing creatinine draw (MCAR, per scheduled visit) | **0.15** | 0, 0.15, 0.30 | ASSUMPTION | No source for transplant-clinic visit adherence was verified |
| Informative re-test (arm R only) | after a draw ≥ 1.20 × personal baseline, one extra draw 3–7 d later | off (default) / on | ASSUMPTION, threshold RANGE-SOURCED | 1.20 sits between the transplant RCVs (14.5–18%) [R7, R8] and the clinical suspicion threshold (>20–25%) [R10] ◐ |
| Tacrolimus trough drawn at a creatinine visit | probability 0.70 | – | ASSUMPTION | KDIGO 5.1 recommends CNI levels at least whenever function declines [R9] ✔, without a fixed frequency. Old v2 used 30% missing (unsourced) |
| Tacrolimus target trough | 9 ng/mL (d<42), 6.5 (d42–180), 5 (d>180) | – | SOURCED [R11] ✔ | Midpoints of the 8–10 / 5–8 / 4–6 ng/mL centre protocol in [R11]. Consensus TDM report [R12] ✔ for context |
| Tacrolimus intra-patient variability (IPV, CV of troughs) | per patient, drawn piecewise-uniform from bins <10%: 14.1%, 10–19%: 32.2%, 20–29%: 26.4%, 30–49%: 18.6%, ≥50%: 8.7% | – | SOURCED [R11] ✔ | Upper edge of the ≥50% bin set to 80% (ASSUMPTION). Troughs = target × lognormal noise with CV = IPV_i |

### 2.3 Events

| Parameter | Default | Levels | Status | Source / rationale |
|---|---|---|---|---|
| Events K in the development cohort (exact) | core grid **5, 10, 20, 40** of N = 200 | + N arm (§3) | DESIGN CHOICE (from the brief) | 2.5%, 5%, 10%, 20% of patients. Registry first-year acute rejection is 6.8% (US adults 2018–19) [R2] ◐, and by age group 7.4–8.8% (18–34 y) vs 5.1–5.4% (older), 2021–23 transplants [R2, R3] ◐. A single-centre cohort found 11.9% overall [R13] ✔. So K = 10–20 brackets contemporary incidence, K = 5 is rarer, K = 40 is high-risk |
| How exact K is achieved | conditional Bernoulli: draw independent event indicators with probabilities p_i and resample until their sum = K | – | DESIGN CHOICE | Replaces the old seed search (LEARNINGS §4). The test cohort is *not* conditioned |
| Tacrolimus IPV effect on rejection | relative risk 2.40 for IPV ≥ 30% (complementary log-log: p_i = 1 − (1 − p0)^RR_i) | 1.0 (arm F) | SOURCED effect size [R11] ✔ | HR 2.40 (95% CI 1.25–4.60). In [R11], IPV was measured d90–180 and the outcome was biopsy-proven rejection within 3 years; applying it to first-year risk is an ASSUMPTION |
| Event timing | truncated exponential on d60–365, scale 100 d (≈47% by d120, ≈73% by d180) | – | ASSUMPTION (shape informed) | Decreasing risk is well documented: 253 of 263 first-year rejections fell within 6 months in [R13] ✔. The exact shape after d60 is assumed |
| Prodrome length L_i | lognormal, median **14 d**, log-SD 0.3 | median 7, 14, 28 | ASSUMPTION | No source was found for the length of the pre-diagnosis creatinine rise. This is the main reason it is a primary factor |
| Prodrome shape | linear ramp in log-creatinine from E−L to E | – | ASSUMPTION | |
| Creatinine rise at diagnosis Δ_i (signal strength) | lognormal, median **0.30**, log-SD 0.3 | median 0.15, 0.30, 0.50 | RANGE-SOURCED | Clinical suspicion at a rise >25% above baseline [R10] ◐; trial definitions use ≥20% or ≥0.4 mg/dL [R10] ◐; subclinical rejection is defined by a rise ≤10–25% [R10] ◐. So 0.15 is near-subclinical, 0.30 is a typical trigger and 0.50 is florid |
| Subclinical fraction (Δ = 0) | 0 | 0.25 (arm S) | ASSUMPTION (range informed) | Prevalence of subclinical rejection on surveillance biopsies varies widely by era and timing: ~5% under tacrolimus/MMF, up to 25% at 1 month in older CNI cohorts [R14] ◐ |
| After the event | patient leaves monitoring (first event only) | – | DESIGN CHOICE | |

### 2.4 Non-rejection creatinine rises ("confounder excursions")

| Parameter | Default | Levels | Status | Source / rationale |
|---|---|---|---|---|
| Rate | 0.40 per patient-year, all patients (Poisson); P(≥1 in d30–365) ≈ 31% | 0.2, 0.4, 0.8 (arm C) | ASSUMPTION (order of magnitude informed) | Hospitalised AKI in 11.6% of recipients over follow-up [R15] ✔; BK virus nephropathy in 1–15% [R16] ✔; CNI toxicity, dehydration and infection are common but were not quantified here |
| Peak magnitude | lognormal, median +20%, log-SD 0.4 | – | ASSUMPTION | Deliberately overlaps the rejection signal (the realism guard carried over from the old project) |
| Duration / shape | uniform 5–21 d, half-sine rise and resolve | – | ASSUMPTION | |

### 2.5 Biomarkers from the old set that are deliberately NOT simulated

| Old variable | Decision | Reason |
|---|---|---|
| eGFR as an independent signal | derived only | Deterministic function of creatinine, age and sex; carries no extra information |
| UPCR, blood pressure, haemoglobin, glucose | dropped | Old values were unsourced; no defensible prodrome magnitudes; they would add parameters without testing anything the brief asks |
| HLA typing, DSA, PRA, donor variables, Banff, pathology text | dropped | Belong to the old ETL/feature mirror, which LEARNINGS §4 drops |
| Early recovery / DGF curve | not simulated | Out of scope (monitoring starts d30) |
| Dropout, death, graft loss | not simulated in core | A possible extension. Censoring handling is a separate validation pitfall from the event-scarcity question |

## 3. Experimental factors (summary; full design in PLAN.md §2.3)

| Factor | Levels (default in bold) |
|---|---|
| Patients N | 100, **200**, 400, 1000 |
| Events K (at N=200) | **5, 10, 20, 40** (core grid) |
| Prediction horizon H | 14, **30**, 60 days |
| Prodrome length (median) | 7, **14**, 28 days |
| Signal strength Δ (median) | 0.15, **0.30**, 0.50 |
| Noise σ_w | 0.05, **0.07**, 0.10 |
| Missing-draw rate | 0, **0.15**, 0.30 |
| Follow-up frequency | sparse, **KDIGO**, intensive |
| Realism arms | IPV effect HR 1 vs **2.4**; excursion rate 0.2/**0.4**/0.8; informative re-test **off**/on; subclinical fraction **0**/0.25 |
| Seeds | replicate r = 1..n_sim per scenario (numpy SeedSequence tree) |

## 4. Analysis constants (DESIGN CHOICES)

| Constant | Value | Rationale |
|---|---|---|
| Landmark grid | weekly from day 56 to 365 − H | Weekly matches KDIGO months 2–3 sampling; the window must lie inside follow-up |
| Feature availability | observations with day ≤ landmark | Same as the old harness; "≤" versus "<" is fixed and tested |
| CUSUM reference value k | 1.0 σ | Half of a ~2σ (≈15% at σ_w=0.07) shift, close to the transplant RCV of 14.5–18% [R7, R8] |
| CUSUM h | calibrated on development data to a target false-alarm rate | Label-free calibration (all monitoring time treated as in-control) |
| Target false-alarm rate a* | 0.5 alarm episodes per patient-year | One false alarm per two patient-years. The full trade-off is also shown as AMOC curves [R21] |
| Detection window (as a study would define it) | alarm in [E − 30, E − 1] | Typical "early warning within 30 days" definition |
| Detection window (truth, evaluation only) | [E − L_i − 7, E − 1] | Locked to the true prodrome. Alarms before that are prognosis, not detection (old-project lesson) |
| Test cohort | N_test = 50,000 per scenario, events unconditional at prevalence K/N; at most 1,500 event and 4,000 non-event patients kept at random, with inverse-sampling weights (DECISIONS D9) | θ_true precise to a few thousandths of AUROC; keeps per-replicate prediction cost bounded. (The plan said "all events + 10% of non-events"; the caps were adopted in Phase 3 so that the cost does not grow with K) |
| Alarm threshold calibration | every method calibrated label-free to a total burden of 0.5 alarm episodes per patient-year on development data (DECISIONS D7) | All monitored time is treated as in-control, so no labels are needed |
| Bootstrap | patient-cluster percentile, B = 1000 (CIs); B = 100 (Harrell optimism, LR and calendar) | |

## 5. References

Clinical:
- [R1] ✔ Inker LA, Eneanya ND, Coresh J, et al. New creatinine- and cystatin C-based equations to estimate GFR without race. *N Engl J Med*. 2021;385(19):1737–1749. doi:10.1056/NEJMoa2102953
- [R2] ✔/◐ Lentine KL, Smith JM, Hart A, et al. OPTN/SRTR 2020 Annual Data Report: Kidney. *Am J Transplant*. 2022;22 Suppl 2:21–136. doi:10.1111/ajt.16982. ◐ "6.8% of adult kidney transplant recipients in 2018–2019 experienced acute rejection by 1 year", from a search excerpt of the full text
- [R3] ✔/◐ Lentine KL, Smith JM, Lyden GR, et al. OPTN/SRTR 2022 Annual Data Report: Kidney. *Am J Transplant*. 2024;24(2S1):S19–S118. doi:10.1016/j.ajt.2024.01.012 (DGF 26.3% in 2022 ✔). 2023 ADR: *Am J Transplant*. 2025;25(2S1):S22–S137. doi:10.1016/j.ajt.2025.01.020 (DGF 26.1% in 2023 ✔). ◐ Age-group acute rejection 2021–2023 transplants from search excerpts of the ADR full texts; confirm the figure numbers
- [R4] ✔ Carobene A, et al. The EuBIVAS project: within- and between-subject biological variation data for serum creatinine using enzymatic and alkaline picrate methods and implications for monitoring. *Clin Chem*. 2017;63(9):1527–1536
- [R5] ✔ Thöni S, et al. Biological variation and reference change value of the estimated glomerular filtration rate in humans: a systematic review and meta-analysis. *Front Med (Lausanne)*. 2022;9:1009358. doi:10.3389/fmed.2022.1009358
- [R6] ✔ Bandaranayake N, Ankrah-Tetteh T, Wijeratne S, et al. Intra-individual variation in creatinine and cystatin C. *Clin Chem Lab Med*. 2007;45:1237–1239. doi:10.1515/cclm.2007.256
- [R7] ✔ Ozturk OG, Paydas S, Balal M, et al. Biological variations of some analytes in renal posttransplant patients: a different way to assess routine parameters. *J Clin Lab Anal*. 2013;27:438–443. doi:10.1002/jcla.21625
- [R8] ◐ Biosca C. *Estudi de la variabilitat biològica en el posttrasplantament renal* (PhD thesis, Universitat Autònoma de Barcelona, 2002; dir. C. Ricós). See also Biosca C, Ricós C, Lauzurica R, et al. *Clin Chim Acta*. 2006;368:188–191 ✔ (its abstract gives no numeric values)
- [R9] ✔ Kasiske BL, Zeier MG, Chapman JR, et al. KDIGO clinical practice guideline for the care of kidney transplant recipients: a summary. *Kidney Int*. 2010;77(4):299–311. Full guideline: *Am J Transplant*. 2009;9 Suppl 3:S1–S155 (PMID 19845597). Recommendations 5.1, 6.2, 8.3, 9.1 read verbatim from the summary PDF
- [R10] ◐ StatPearls: Acute Renal Transplantation Rejection. NCBI Bookshelf NBK553074 ("rises to more than 25% of the baseline value... suspect allograft rejection"). Trial-protocol definitions (≥20% or ≥0.4 mg/dL) and subclinical definitions (≤10/20/25%) came from search excerpts. **Before citing, replace them with specific primary sources**
- [R11] ✔ Benning L, Wittig L, Reineke M, et al. The importance of staying within range: associations between tacrolimus intrapatient variability and kidney transplant outcomes. *Front Immunol*. 2026;17:1739104. doi:10.3389/fimmu.2026.1739104
- [R12] ✔ Brunet M, van Gelder T, Åsberg A, et al. Therapeutic drug monitoring of tacrolimus-personalized therapy: second consensus report. *Ther Drug Monit*. 2019;41(3):261–307. doi:10.1097/FTD.0000000000000640
- [R13] ✔ Lee J, Son S, Ju M, et al. Timing of first acute rejection and long-term kidney allograft survival in the contemporary calcineurin-inhibitor era: a single-center cohort study (2000–2018). *J Clin Med*. 2026;15:5336. doi:10.3390/jcm15145336
- [R14] ◐ Subclinical-rejection prevalence figures (≈4.6% under tacrolimus/MMF; 25%/10.2%/8.3% at 1/3/12 months in an older CNI cohort) came from search excerpts of "Surveillance protocol kidney transplant biopsies: their evolving role in clinical practice" (*Am J Transplant*) and cited primary studies. **Confirm the primary sources before citing**
- [R15] ✔ Mehrotra A, Rose C, Pannu N, et al. Incidence and consequences of acute kidney injury in kidney transplant recipients. *Am J Kidney Dis*. 2012;59(4):558–565. doi:10.1053/j.ajkd.2011.11.034
- [R16] ✔ Hirsch HH, Randhawa PS; AST Infectious Diseases Community of Practice. BK polyomavirus in solid organ transplantation—Guidelines from the American Society of Transplantation Infectious Diseases Community of Practice. *Clin Transplant*. 2019;33(9):e13528

Methodological (all ✔):
- [R17] Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med*. 2019;38(11):2074–2102. doi:10.1002/sim.8086
- [R18] Page ES. Continuous inspection schemes. *Biometrika*. 1954;41:100–115 (standard reference, not re-checked online)
- [R19] Hawkins DM. Self-starting cusum charts for location and scale. *The Statistician*. 1987;36(4):299–316. doi:10.2307/2348827
- [R20] Snoke J, Raab GM, Nowok B, Dibben C, Slavkovic A. General and specific utility measures for synthetic data. *J R Stat Soc Ser A*. 2018;181(3):663–688
- [R21] Fawcett T, Provost F. Activity monitoring: noticing interesting changes in behavior. *Proc 5th ACM SIGKDD (KDD '99)*. 1999:53–62
- Further methodological references (sample size, internal validation, calibration, leakage, CV pitfalls) are listed in PLAN.md §8.

### Added 2026-10-14 (literature search on the pre-rejection creatinine course)

No source gives the length or size of the pre-diagnosis rise; both stay ASSUMPTION. Sources found, all ✔ (bibliographic details checked on Europe PMC/PubMed):
- [R40] ✔ Knapp MS, Cove-Smith JR, Dugdale R, Mackenzie N, Pownall R. Possible effect of time on renal allograft rejection. *Br Med J*. 1979;1(6156):75–77. doi:10.1136/bmj.1.6156.75. Abstract: the change from falling to rising creatinine at rejection onset is "a sudden event"; 22 episodes, 16 recipients. Supports the prodrome *shape* (abrupt change of trend).
- [R41] ✔ Trimble IM, West M, Knapp MS, Pownall R, Smith AFM. Detection of renal allograft rejection by computer. *Br Med J (Clin Res Ed)*. 1983;286(6379):1695–1699. doi:10.1136/bmj.286.6379.1695. Multiprocess Kalman filter on serial creatinine/urea, 28 recipients: 31/32 clinician-confirmed episodes of deteriorating function detected (29 with creatinine alone), earlier than the clinician (median one day before treatment), 11 unexplained alarm days of 1,259. Prior art for patient-specific monitoring. ◐ for the numbers: abstract only; full text not read.
- [R42] ✔ Bromberg JS, et al.; ProActive Investigators. Elevation of donor-derived cell-free DNA before biopsy-proven rejection in kidney transplant. *Transplantation*. 2024;108(9):1994–2004. doi:10.1097/TP.0000000000005007. 424 biopsied recipients (26 ABMR, 62 TCMR). Serum creatinine did not discriminate rejection from non-rejection biopsies in advance or at biopsy; a non-significant rise appeared only shortly before TCMR biopsies. Note that the comparison is against non-rejection biopsies (52% for cause), not against each patient's own baseline.
- Not used: Smith & West, *Biometrics* 1983;39:867–878 (same Kalman-filter monitoring; the scanned full text could not be read). Trial-protocol rejection definitions (≥20% or ≥0.3–0.4 mg/dL above baseline) come from ClinicalTrials.gov protocols, not peer-reviewed papers.

### Added 2026-10-14 (review run, DECISIONS D14): parameters of the post hoc arms

All values below are **ASSUMPTIONS**. They were chosen as clear stresses for the label-free CUSUM, not as estimates, and no source was sought or found for them. In every arm the defaults of §2 are unchanged, and at their default values (0 / exogenous) these options leave the cohorts bit-identical.

| Arm | Parameter (configs/base.yaml) | Value | Effect checked on a 20,000-patient cohort |
|---|---|---|---|
| `ar` | `measurement.ar_fraction`, `ar_tau_days` | 0.5 of the residual variance follows an Ornstein–Uhlenbeck process, τ = 30 d | lag-7 d correlation 0.40, lag-30 d 0.19; marginal SD 0.070; robust σ̂ 0.059 |
| `heavytail` | `measurement.t_df` | Student-t, 3 df, scaled to SD σ_w | SD 0.069, kurtosis ≫ 3; robust σ̂ 0.052 |
| `recovery` | `patients.recovery_median`, `recovery_log_sd`, `recovery_tau_days` | excess creatinine at day 30, median 15% (log-SD 0.5), decaying with τ = 30 d | personal baseline (first 3 draws) inflated by a median 11%; offset 5% at day 60, ~0 after day 150 |
| `drift015` | `patients.drift_sd_per_year` | 0.15 (default 0.05) | — |
| `triggered` | `events.diagnosis: triggered`, `trigger_ratio` 1.20, `trigger_delay_min/max` 2/7 d, `protocol_biopsy_day` 90, `protocol_biopsy_fraction` 0.5, `presentation_factor` 2.0 | The rejection starts at E − L and rises at the same log-linear slope until diagnosis. Diagnosis comes at the earliest of: a for-cause biopsy 2–7 d after the first post-baseline draw ≥ 1.2 × baseline; a protocol biopsy at day 90; or presentation after 2L | 60% for-cause, 7% protocol, 33% presentation. Median true rise at diagnosis 0.45 (default 0.30). Last pre-diagnosis draw ≥ 1.2 × baseline in 73% of events (default 28%). The 1.20 ratio is the re-test threshold above (between the transplant RCVs [R7, R8] and the clinical-suspicion threshold [R10]) |
| `adverse` | all five above | — | — |
| `timing50`, `timingflat` | `events.timing_scale_days` | 50 d; 10^6 d (≈ uniform on d60–365) | event-day quartiles 73/91/125 (92% by d180) and 133/203/283 (41% by d180), against 86/119/179 (75%) |
