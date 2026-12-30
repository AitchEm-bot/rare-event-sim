# E5 full simulation checkpoint — 22 December 2026

## Completion and verification
Author-approved E5 grid completed: 7 scenarios, 500 replicates per scenario, 3,500 total; 98,000 comparison records, 98,000 defined intervals (minimum 835/1,000 bootstrap draws), 392 summary rows including all 500 and post-pilot 480 groups. Zero logged replicate failures; runner and reporting exit codes 0. All 1,120 original pilot and 3,360 calibration pilot rows matched their corresponding full-run fields to absolute tolerance 1e-12; largest numeric difference 4.44e-16. Exact cross-platform replay of the original study remains separate and unresolved. The interrupted runs resumed only missing records with the same source/config signature, Python 3.11.9 and matching locked dependency versions; no scientific configuration was changed.

## Full-run gate review (not yet author-reviewed manuscript text)
The target monitoring alarm burden was 0.5 episodes per patient-year. Across 42 scenario/strategy/episode-rule cells, mean detector burden was within the specified 0.45–0.58 band in 42/42 fitted-score versus 27/42 OOF conditions. CUSUM was unchanged and met its tighter 0.49–0.51 band in 31/42; both methods met their respective bands in 31/42 fitted versus 23/42 OOF. The post-pilot 480 results preserved the pattern (42 vs 27 detector; 30 vs 22 joint). Mean burden does not ensure within-replicate matching. Fitted development scores are in-sample, not independent calibration; no test thresholds were chosen.

Common consecutive-run, all-development final models, mean independent test burden (all 500):

| Scenario | OOF detector | Fitted detector | CUSUM |
|---|---:|---:|---:|
| Core K5 | 0.528 | 0.505 | 0.514 |
| Core K10 | 0.547 | 0.506 | 0.498 |
| Core K20 | 0.528 | 0.502 | 0.493 |
| Core K40 | 0.512 | 0.511 | 0.507 |
| Null K5 | 0.426 | 0.505 | 0.513 |
| Null K20 | 0.479 | 0.506 | 0.493 |
| Null K40 | 0.498 | 0.499 | 0.503 |

At core K5 the paired fitted-minus-OOF change in absolute detector burden error was -0.2103 (MCSE 0.0126), despite similar mean burdens; avoid interpreting mean agreement alone as stability. For the 500-replicate AUROC summaries, maximum MCSE for mean estimate/reference/bias was 0.00833/0.00362/0.00947. Monitoring maxima were 0.01766/0.00701/0.01893; 30 estimated-difference and 36 bias summary cells exceed 0.01. Consequently the monitoring precision gate is not fully met. No replicate expansion without separate approval.

Fixed-prediction paired intervals did not reliably cover reference differences: conditional coverage across all full-grid cells was 0.488–0.890 for AUROC, 0.114–0.902 for fitted-score sensitivity and 0.090–0.870 for OOF sensitivity. These are relative to the finite independent synthetic test reference and include different validation strategies and windows, not clinical coverage. The abstention rule's regret effect varies by pair. For core K5 CV AUROC LR minus calendar, 24.2% intervals were decisive, 78.5% of decisive calls directionally correct, and mean regret change versus point selection was -0.0143 (MCSE 0.00238). For core K40 CV hybrid minus LR, corresponding values were 9.2%, 54.3%, +0.00346 (MCSE 0.000303). Do not generalise a benefit of the abstention rule to all method pairs.

## Next decision
Computational completion and pilot consistency passed. Burden matching and monitoring MCSE gates are not universal passes; E6 must not be represented as started or approved for full execution on these grounds. Review the full tables, specify headline estimands and acknowledge limitations; the previously prepared E6 pilot remains held until author review. No manuscript edits or GitHub push. AI assistance: ChatGPT restored/backed up environment, resumed run, validated results, generated descriptive summary and archive. Scientific interpretation and author review pending. No clinical claims or universal minimum event count.

Archive retains full raw parquet records, summary and replay tables, frozen run specification, exit records, execution and reporting logs, and the dependency lock. Synthetic test cache is excluded (regenerable); previous code checkpoints remain separate.
