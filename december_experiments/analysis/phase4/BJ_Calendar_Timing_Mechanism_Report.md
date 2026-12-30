# Calendar-only AUROC: generator mechanism audit (23 December 2026)

Status: completed exploratory mechanistic audit; not a new clinical validation experiment.
The frozen generator and reference test datasets remain unchanged.

## Mechanism
Calendar logistic regression has one nonconstant feature, log elapsed time. Any nonzero fitted coefficient yields the ranking of time alone (ascending or descending); an intercept or coefficient magnitude cannot affect AUROC. For the same reference population, the two AUROCs sum to one, including half credit for ties. This constrains the variability of its reference AUROC and should not be mistaken for stable probability calibration. The audit uses the frozen weighted reference landmark instances at the 30-day horizon.

In the simplified fixed-event-count generator, let p=K/N and F(t) denote the conditional event-time CDF. Unconditional 30-day event mass is p[F(t+30)-F(t)]; the theoretical event-free risk-set fraction is 1-pF(t). Their ratio is the theoretical horizon event risk among patients still event-free (ignoring additional observation eligibility). The actual reference risk-set and eligible-landmark prevalences are separately measured.

Example, K=20 (early vs late reference landmarks, day 63 vs 301):

| Timing mechanism | Unconditional event mass | Theoretical conditional risk | Empirical eligible prevalence |
|---|---:|---:|---:|
| Core (scale 100 days) | .02640 → .00244 | .02649 → .00270 | .02742 → .00233 |
| Concentrated (scale 50 days) | .04259 → .00037 | .04284 → .00041 | .04407 → .00038 |
| Near-flat | .00984 → .00984 | .00985 → .01068 | .01020 → .01174 |

The core and concentrated-schedule declines are driven predominantly by declining event-time mass, not depletion alone. In the flat mechanism, unconditional event mass is approximately constant and risk-set depletion instead slightly raises conditional risk.

## Reference discrimination
Descending time AUROC is .710/.703/.686 at core K=5/20/40; .827/.820/.812 with concentrated timing, and approximately .501/.495/.484 with near-flat timing. Ascending rankings are complementary. The archived fitted calendar AUROC exhibits at most two unique values (rounded to eight decimals) within each inspected scenario. For core K=5, 953/1000 fitted models achieved the higher ranking and 47 the lower ranking; K=10, 491/500 achieved the higher ranking; K=20 and 40, all 500 each achieved the higher ranking. In near-flat timing both rankings were near chance. This is compatible with sign changes in the fitted coefficient rather than continuously varying rankings. These counts are from archived replicate-level reference AUROC records, not independent clinical patients.

## Implication for rewrite
The time-only baseline is essential to separate discrimination from biomarker information. Report its generator-dependent reference ranking, avoid treating low AUROC variance as proof of calibration/reliability, and distinguish unconditional event mass from conditional risk among the at-risk patients. This is a post-hoc explanatory calculation, not an a priori experimental gate or clinical estimate. The absolute values are conditional on the chosen reference population, horizon and weighting. E2 distribution-shift and incremental-value checks remain pending.

Sources and reproducibility: bj_calendar_riskset.py, bj_calendar_reference_audit.py, timing_riskset_by_day.csv, calendar_slope_reference_auc.csv, calendar_archived_sign_distribution.csv. No generator parameters were modified.
