# E5 calibration sensitivity pilot — 22 December 2026

## Status
Completed 140 replicates (20 in each of seven scenarios): IDs 1–10 reproduce the previous pilot and IDs 11–20 are new to E5. Both prewritten calibration protocols retained, no original records modified. All 3,360 comparison records and all 3,360 paired intervals are defined (minimum 851 of 1,000 paired bootstrap draws). Compared all 840 prior monitoring rows, with all fields matching to absolute tolerance 1e-12 (largest numerical difference 2.22e-16, CSV round-trip). Full 100-test suite passed with two expected all-missing-feature warnings. Additional full-run composition test passed independently. Pilot run time 27.3 s for replicate jobs with six workers, excluding test cache generation.

## Why this matters
Pooled OOF scores and predictions from the subsequently refitted model can have different scales. At scarce event counts, transferring a threshold between these scores can change the realised alarm burden considerably. A comparison that targets equal burden on development data may not actually achieve equal burden on independent data. The sensitivity experiment calibrates the fitted model's own development scores and, within each CV fold, uses only training-patient scores. This is label-free threshold setting but the model was trained on those patients, so it is not independent calibration. Neither protocol uses test data to set thresholds. CUSUM is unchanged.

## Results (pilot, not final manuscript numbers)
Common consecutive-run rule, 20 replicates per scenario, all-developed final methods after CV:

| Scenario | Original OOF detector | Fitted-score detector | CUSUM |
|---|---:|---:|---:|
| core K5 | 0.334 | 0.477 | 0.499 |
| core K10 | 0.492 | 0.490 | 0.491 |
| core K20 | 0.494 | 0.489 | 0.499 |
| core K40 | 0.502 | 0.493 | 0.512 |
| null K5 | 0.295 | 0.488 | 0.499 |
| null K20 | 0.454 | 0.504 | 0.500 |
| null K40 | 0.394 | 0.499 | 0.516 |

Target: 0.5 alarm episodes per patient-year. Mean burden is not a guarantee of burden matching in each replicate. At core K5, absolute error from the target averaged 0.288 with OOF and 0.045 with fitted-score calibration; paired change -0.243 (MCSE 0.045). Fitted-score protocol met detector mean-burden range 0.45–0.58 for all 42 scenario/strategy/rule combinations, versus 18/42 with OOF. On new seeds 11–20 alone it met 38/42 versus 21/42. CUSUM was unchanged and its stricter 0.49–0.51 mean-burden gate passed 18/42 combined conditions; therefore both methods jointly met both ranges only 18/42 fitted vs 10/42 OOF. This is not a full pass for matched burden and is not proof of improved sensitivity. Report all comparisons and any failures.

## Full E5 author approval and next action
Alghala explicitly approved 500 replicates per scenario (3,500). Full-run protocol frozen in notes/E5_FULL_RUN_ADDENDUM.md, before launch. Both OOF and fitted-score protocols preserved. Original AUROC comparisons preserved with shared partitions. Report IDs 1–500 and 21–500 separately, so the 20 pilot replicates remain identifiable. Do not claim that 500 replicates guarantees MCSE <= 0.01; the fitted K5 monitoring bias estimate from the pilot would need approximately 652 replicates if the observed SD persists. Full numerical results and gate decisions are separate from this pilot report. E6 not started.

The full runner is resumable only with the exact matching source/config signature, and requires explicit approval switch. This checkpoint is the code and pilot, not the completed full run. No GitHub push or Overleaf edits.

## Reproduction
Copy new files to corresponding paths in correct working repo after the previous E5 pilot files. Use prior Python 3.11.9 lock.
    
    python scripts/run_e5_calibration.py --out results/e5_calibration_copy --reps 20 --workers 6
    python scripts/report_e5_calibration.py --run results/e5_calibration_copy --original /path/to/e5_pilot/tables/replicate_records.csv
    python -m pytest -q

Full run (already approved and initiated locally) uses:

    python scripts/run_e5_full.py --out results/e5_full_copy --workers 8 --approved-500

If interrupted, add --resume to the same path and environment. Output signatures prevent mixing changed analysis code/config. For complete results:

    python scripts/report_e5_full.py --run results/e5_full_copy --original /path/to/e5_pilot/tables/replicate_records.csv --calibration /path/to/e5_calibration/tables/replicate_records.csv

Caches are not bundled: they are generated using the existing generator. No calibration or scoring method in historical results was replaced.

## AI assistance and limitations
ChatGPT specified the additional post hoc calibration protocol, implemented and tested it, ran the paired sensitivity pilot and wrote the full-run program. Alghala confirmed the larger run. Co-author technical review still required. Earlier Phase 1 cross-platform exact replay and full prose ledger exceptions remain open. The pilot is descriptive and not suitable for final conclusions.
