# Core timing-only versus LR reference performance (23 Dec, post hoc audit)

Directly read original main raw `strategy=true`, H=30 AUROC and AUPRC for calendar and LR. Pair within scenario and replicate; 2500 replicate pairs, no missing records and no ties in either metric.

| K | n | Calendar > LR AUROC | Calendar > LR AP | Mean AUROC difference (MCSE) | Mean AP difference (MCSE) |
|---:|---:|---:|---:|---:|---:|
|5|1000|94.7%|46.4%|+.044640 (.002252)|−.000138 (.000044)|
|10|500|97.6%|37.8%|+.036808 (.002197)|−.000850 (.000114)|
|20|500|98.0%|20.8%|+.023862 (.000894)|−.002924 (.000155)|
|40|500|50.6%|4.4%|+.003024 (.000577)|−.010795 (.000288)|

This supports the original rounded 95–98% statement only for core AUROC at K5–20, resolving fix.md's specific numerical concern. It cannot support a general superiority claim: the same paired models favour LR on AP in a majority of replicates, increasingly so at larger K. The absolute AP differences at low K are small; do not confuse percentage of wins with magnitude or clinical utility. Both are finite independent synthetic reference performance measures, not externally validated clinical estimates. This is descriptive post hoc reanalysis, not a new hypothesis test.

Reproduce with check_calendar_pairs.py and archived raw files; machine-readable output calendar_pairs.csv. This check complements the E7 archive analysis and the separate generator timing mechanism report.
