# Additional monitoring comparators — complete pilot (23 December 2026)

130/130 replicates (13 scenarios × 10) are complete. The added EWMA, Hawkins-inspired self-starting CUSUM, and Gaussian local-level filter passed a future-data score perturbation test. Their specifications and approximations are in bj_extensions/notes/BJ_NEW_MONITOR_PILOT_SPEC.md. These are not optimised or clinically validated algorithms.

The core, prodrome-locked window, common consecutive-run episode rule produced the following mean sensitivities:

| Events | Original CUSUM | EWMA | Self-starting | Local-level | RCV |
|---:|---:|---:|---:|---:|---:|
|5|0.367|0.251|0.294|0.257|0.184|
|10|0.350|0.243|0.304|0.245|0.180|
|20|0.341|0.241|0.283|0.248|0.172|
|40|0.342|0.244|0.297|0.236|0.158|

Original CUSUM has the highest core means in this pilot, but realised false alarm burdens are unequal (core means across methods span approximately 0.399–0.506 per patient-year). The alternative episode rules and non-core families are included in new_monitor_pilot/cell_summary.csv, with replicate SD and MCSE. A 10-replicate pilot cannot support final comparative claims. A prespecified adequately powered, burden-compatible full comparison and author-approved new-monitor definitions are still needed. This does not establish that the original CUSUM outperforms all possible implementations or that any is clinically useful.

Calibration searches use the existing binary-search style with a final <=target check. For consecutive-run or refractory episode definitions, threshold-to-episode count need not be monotone; do not claim the globally minimal feasible threshold. Report realised burdens, and use an exact/discrete threshold search or separately specified monotonic calibration alternative in any final sensitivity analysis.
