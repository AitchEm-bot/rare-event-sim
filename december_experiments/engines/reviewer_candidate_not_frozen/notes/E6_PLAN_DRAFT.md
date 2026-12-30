# E6 — Minimum viable events and claim ladder
Draft dated 22 December 2026. Based on fix.md E6 and the lab rehearsal results/rehearsal/mve_table.md. E5 is still running: no E5 full-run results have been assumed or inserted here. This is planning only; no new E6 simulations have been run.

## Aim
We asked how the ability to make a reliable comparative performance claim changes as the number of rejection events increases. E6 extends the paired patient-cluster bootstrap approach in E5, rather than selecting a single universal event threshold.

## Design proposal
Retain the original simulation, all fixed generator settings, H=30 days, weighted independent reference samples, shared patient partitions, 1,000 paired patient-level bootstrap draws, and the original E5 comparison/selection rule. Retain both monitoring calibration protocols, with both windows and all three episode rules. Do not change threshold calibration in response to E5 results unless separately documented as a further sensitivity analysis. The three comparisons are LR minus calendar AUROC, hybrid minus LR AUROC, and detector minus CUSUM sensitivity.

Existing E5 scenarios: N=200, K=5,10,20,40 (2.5%, 5%, 10%, 20% respectively). Use their completed 500-replicate results once verified, including negative-control scenarios. These rows jointly vary prevalence and event count and must not be interpreted as an isolated event-count effect.

Proposed extension holds the simulated event proportion at 10%, matching the existing K=20 reference scenario:
    
| Scenario | N | K | Event proportion |
|---|---:|---:|---:|
| Bridge | 400 | 40 | 10% |
| Higher count | 800 | 80 | 10% |
| Higher count | 1600 | 160 | 10% |
| Negative-control bridge | 400 | 40 | 10% |
| Negative control | 800 | 80 | 10% |
| Negative control | 1600 | 160 | 10% |

Negative controls remove the creatinine event signal using the original generator setting; retain other inputs and timing. This is a proposed design choice, not a clinical prevalence estimate. The K=40 bridge distinguishes N/prevalence changes from the original core K=40. Use a fixed-proportion curve at K=20,40,80,160, and present the original low-event varying-proportion series separately. If a fixed-proportion curve is desired below K=20, add N=50/K=5 and N=100/K=10 before analysing results, not retrospectively based on power.

Director's guide: begin with a 50-replicate pilot per new scenario including K160, then seek author approval for at least 250 replicates per row. Record measured runtime, valid CIs, burden, and MCSE. No full E6 run until the E5 review and approval of this proposed design.

## Estimands and decision rule
For each pair, strategy, scenario, and (monitoring) calibration protocol/window/rule:
- Estimated paired difference, paired 95% CI and independent test reference difference for each replicate.
- Rate of decisive calls (CI excludes zero), directional correct-decision rate among replicates with nonzero reference difference, including inconclusive CIs as non-successes, with conditional rates separately when reference difference >0 and <0. Also report sign agreement among decisive calls, coverage, interval failure, and selection regret.
- The proportion of correct decisive calls is a simulation-specific measure of detection probability, not a universal power calculation. The independent reference performance is a finite-sample estimate; avoid certainty about its sign when close to zero.
- For negative controls, report CI exclusion, reference differences, false-superiority rate conditional on a nonpositive reference difference, and wrong-direction calls. Removing creatinine signal does not set every comparator difference exactly to zero (time and other predictors can remain informative); do not label generic CI exclusion as formal type I error unless a true null is established. If desired, report near-zero absolute reference difference <=0.01 as a descriptive sensitivity analysis, explicitly not an equivalence margin or an exact null.
- Use observed E5 reference performance, not invented effect sizes. Keep the existing E5 distinction between final-refit and split-trained reference performance; evaluate like-for-like study window primary, simulated prodrome window secondary for monitoring.
- Require realised burden gate for monitoring (director's 0.45–0.58 supervised and 0.49–0.51 CUSUM mean test range); report both rates where not achieved. Do not make an equal-burden superiority claim when gates fail. Report both OOF and fitted-score calibration, including any mismatch.

## Minimum-viable-events curve and claim ladder
Compare correct-direction decisive rates to prespecified 80% guide threshold with MCSE and binomial intervals. Define the minimum tested event count attaining 80% separately for every pair/strategy and protocol, not a universal minimum. If no row reaches 80%, report "not reached within the tested range"; do not interpolate or extrapolate a threshold. If the binomial uncertainty spans 80%, mark it uncertain. For a stronger comparative claim require acceptable coverage and false superiority evaluation plus monitoring burden where applicable. Report any later decline rather than pretending monotonicity.

Claim ladder per K: feasibility (computational/defined metrics); calibration (only where supported by independently evaluated calibration measures, existing E5 burden is not risk calibration); lead-time case series (descriptive only, E8 supplies lead-time diagnostics); comparative performance (only on the relevant pair satisfying the comparative evidence gates). Do not claim clinical accuracy or general clinical eligibility. The lab rehearsal informs structure, not expected numerical results.

## Prespecification and provenance
Add to Table B4 and decision log after approval: "To examine the reliability of comparative claims across event counts, we extended the paired-validation analysis to larger simulated samples at a fixed rejection proportion. The analysis was specified post hoc, before running the extension." Preserve original manuscript and all previous results. No claims of E5 completion, and no E6 code/run yet. Proposed fixed event proportion and bridge/negative-control design require author approval. The new plan was drafted with ChatGPT assistance; final scientific decisions remain with authors. 
