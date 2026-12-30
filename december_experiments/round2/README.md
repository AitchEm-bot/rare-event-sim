# Round-two post hoc revision — 25 December 2026
This folder contains derived analyses only. No original simulation outputs, seeds, configurations or engines were modified. Use the original repository incorporating the December handoff as the input; write results to a separate, empty output directory. The pre-review manifest is preserved here.

## Reproduction of the derived results
Run from the repository root in Python with pandas, numpy, pyarrow, scipy, matplotlib and PyYAML (see the frozen environment lock). These commands are read-only checks/extracts, not new simulation fits. Replace OUT with an absolute directory outside the repository; each command has its own output subfolder.

```bash
python december_experiments/round2/r1_r5/analyze_r1_r5.py --overlay . --out OUT/r1_r5
python december_experiments/round2/r1_r5/analyze_r1_original.py --original . --out OUT/r1_r5
python december_experiments/round2/r1_r5/analyze_r1_cross_archive.py --original . --overlay . --out OUT/r1_r5
python december_experiments/round2/r2_r3/analyse_e5_e6.py --experiments december_experiments --out OUT/r2_r3
python december_experiments/round2/r2_r3/analyse_archived_monitoring.py --repo . --experiments december_experiments --out OUT/r2_r3
python december_experiments/round2/r4_audit/r4_regret.py december_experiments/results/e5_full/tables/replicate_records.csv OUT/r4_audit
python december_experiments/round2/r4_audit/riskset_reporting.py december_experiments/analysis/phase4/timing_riskset_by_day.csv OUT/r4_audit
```
The original archived files and source identity checks must be present. If a check fails, investigate, rather than relaxing it. These scripts were run against separate copies of the original repository and December overlay during revision; their merged-repository invocation above has not independently been replayed on Windows. CSVs and PDFs are the derived outputs. The historical gate reports and manuscript evidence scripts are preserved for provenance; they are not the current analysis of alarm-burden differences.

## Evidence map
- R1: r1_r5 native Table 3; direct detector/nonreset comparison is a paired cross-archive join with ten identical source hashes, equivalent configs except horizons and exact native reference output matches. The changed recurrence and episode rule are not isolated.
- R2: r2_r3 paired sensitivity/total and false alarm differences, 50-scenario maps, exploratory interpolated matched-burden results without extrapolation.
- R3: r3_fixed_prevalence_native_headline.csv (native Fig. 3 and null figure), full paired data summaries, approximate detectable difference 2.8 × empirical SD of internal paired estimates, not MCSE nor a universal sample size.
- R4: r4_audit default-comparator regret analysis, including paired MCSE.
- R5: r1_r5 conditional coverage and 500-record null K5 degeneracy audit.
- R6: revised abstract, discussion, tables and figures. Risk-set timing and pilot reporting in the supplement.
