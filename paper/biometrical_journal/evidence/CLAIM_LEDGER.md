# Main-text numerical claim ledger
Selected headline assertions are checked by verify_headlines.py; other rows identify sources for author review. Evidence traces are not an independent simulation reproduction.

| Claim | Source / filter | Status |
|---|---|---|
| K5 optimism, reference AUROC/AP/lift | draft_core_discrimination.csv; K=5, lr/lgbm/calendar | script checked |
| Archived robustness optimism, CV absolute error, coverage | archived_robustness_overview.csv; claim rows | script checked |
| K5 RMSE and SD, CV spread | core_auroc_validation_source.csv; K=5, method lr/lgbm; text_numbers.json, key_numbers.json | source review |
| E5 replicate counts, coverage, pair-specific regret | BJ_E5_Full_Report.md; e5_summary.csv all_500, CV, relevant pair and scenario | coverage script checked; regret source review |
| E6 replicate counts and benchmark/burden gates | BJ_E6_Closeout_Review.md; e6_gate_counts.csv; e6_gate_review_all_cells.csv; integrity_final.log | gate counts script checked; run counts in log/report |
| E6 K160 correct-decisive rates, CI, burdens and joint gate | e6_headline_review.csv, E6_all250, signal, K160, listed pair/protocol | script checked |
| Metric-dependent top method 30/50; K20 AP contrast; calendar/LR counts | descriptive_top_method_changes.csv; core_paired_reference_differences.csv; calendar_pairs.csv | top change and AUROC counts script checked; AP contrast source review |
| Timing-only mechanism, stratified AUC and timing shift | BJ_Calendar_Timing_Mechanism_Report.md; BJ_Calendar_NCV_Report.md; calendar_slope_reference_auc.csv; calendar_archived_sign_distribution.csv | source review |
| Archived K10 common-rule monitoring | draft_monitoring_panel_A.csv; K10, lr/cusum | script checked |
| E5 burden counts and K5 pair | e5_burden_summary.csv all_500; draft_monitoring_panel_B.csv K5 fitted | gate totals script checked; pair source review |
| Negative control native sensitivity | table4_monitoring.csv; text_numbers.json; original appendix archive | source review |
| Oracle observation fractions/headroom | all_event_ceiling_summary.csv; BJ_E8_Ceiling_Report.md | source review |
| Pilot counts, reactivity failure, nested CV and .632+ | BJ_Pilot_Closeout_Review.md; reactivity_review.csv; fixed_grid_review.csv; validation_review.csv; BJ_E3_E4_Audit.md | source review; exploratory |
| DGM and design parameters | original legacy source; original supporting Appendix A/B; BJ_Phase2_Author_Decisions.md | author review required |

## 25 December second-review update
This entry supersedes earlier alarm-band eligibility claims and the old "160 events not enough" interpretation. Earlier evidence and reports are historical, not deleted. See `december_experiments/round2/README.md` and the exact CSVs in its evidence map for revised Table 3, Figure 3, Figure 4 and coverage/regret checks. The main and supplemental PDFs reflect these revisions; the earlier author-review PDF is historical.
