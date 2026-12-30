# E7 archived-results checkpoint — 22 December 2026

Simulation-only Path B. Existing H30 results, 50 scenarios, six methods, 300 scenario/method rows. No fresh simulations or manuscript changes. The archived AUPRC implementation is average precision. Reference lift is average precision divided by weighted positive **landmark** prevalence of the exact independent synthetic test sample (not patient event fraction K/N). Stored reference prevalence is constant across replicates and methods in each scenario, so mean/SD/MCSE of reference lift can be obtained by scaling AP. Internal strategy-specific denominators are not all stored: do not mislabel reference-normalized internal AP as internal lift. Pooled CV and apparent AUROC/AP optimism and MCSE are retained side by side in the candidate table.

## Descriptive ranking result
The highest mean reference method differs between AUROC and AP in 30 of 50 existing scenarios, including all four core scenarios. AP and reference lift necessarily have identical within-scenario ranking. This is a ranking of means, not a test of superiority. The primary core summary:

| K | Highest mean AUROC | Highest mean AP / lift | AP winner lift |
|---:|---|---|---:|
| 5 | Calendar 0.690 | LR 0.00521 | 2.07 |
| 10 | Calendar 0.701 | LR 0.01109 | 2.22 |
| 20 | Calendar 0.703 | Hybrid 0.02414 | 2.29 |
| 40 | Hybrid 0.692 | LR 0.05188 | 2.35 |

Independent paired raw-record calculation used all 2,500 core replicates. LR minus Calendar mean reference AP differences K5/10/20/40: +0.000138/+0.000850/+0.002924/+0.010795 (MCSE 0.000044/0.000114/0.000155/0.000288). Their corresponding mean AUROC differences are negative: −0.044640/−0.036808/−0.023862/−0.003024. Thus the descriptive mean conclusion depends on metric, without claiming a clinical or statistically universal winner. At K20 Hybrid minus LR mean AP is only +0.000042 (MCSE 0.000116); the top-mean ordering is not robust evidence of a difference. Across replicate-level AP rankings, LR exceeds Calendar in 53.6%, 62.2%, 79.2%, 95.6%, respectively; this is not the probability of clinical superiority.

## Remaining integration
E7 existing-data analysis complete. Incorporate this into final Tables 2–3 and E2 robustness map with new variants/comparators once complete. Revisit the prior AUROC-only ranking statement so it remains explicitly AUROC-specific; add AP/lift uncertainty and reference prevalence. Do not claim a training-independent test of the clinical models. E7 is a post hoc shift of metric emphasis, to document in Table B4. No changes to existing code engine or paper. AI assistance: ChatGPT generated analysis specification, scripts, paired checks and report; author interpretation pending.
