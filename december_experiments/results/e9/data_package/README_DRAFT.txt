REVIEWER REPRODUCIBILITY PACKAGE — DRAFT
23 December 2026. Simulation only. Nothing in this package is a clinical validation.

1. AUTHORITATIVE INPUTS
Original frozen main archive and raw results, original review results, and separate
post-hoc run specifications in phase2. Preserve them. The manuscript source is not
yet rewritten. The consolidated reviewer engine is a candidate, not the engine
used to generate the stored data. For actual regeneration use the correct frozen
source directory as recorded in each run specification; do not replace it silently.

2. ENVIRONMENT
Python 3.11.9; checkpoint/requirements-linux-py311.lock.txt. Set OMP_NUM_THREADS,
OPENBLAS_NUM_THREADS, MKL_NUM_THREADS, NUMEXPR_NUM_THREADS to 1 before Python.
The original Windows numerical environment is not fully reconstructed. Five
archived replay comparisons had nonzero floating-point/ranking differences, with
maximum observed discrepancy approximately 0.000386; no tolerance approved as
a substitute for exact reproduction. Separate same-Linux candidate comparisons
passed for a smoke and one full core seed (819 and 1067 non-timing records).

3. RANDOM STREAMS
Original configs/base.yaml root seed 20261004. src/restest/data.py
replicate_seedseq uses numpy SeedSequence(root, spawn_key=(rep,)); finite
reference test uses a separate TEST_SPAWN_KEY. The generator and runners spawn
child streams; E5 paired comparisons use replicate ID, branch tag and stable
key hash in paired_e5.py. Each procedure uses deterministic keys and a common
finite synthetic reference for paired comparisons in a scenario. Never change
random-stream names or scheduling semantics in the name of consolidation.

4. TWO-TIER REPRODUCTION
See checkpoint/REPRODUCE_DRAFT.md and audit2/REPRODUCE_FOLLOWUP.md:
(a) archive-only table builders, in a disposable copy, avoiding refitting;
(b) reduced/full runs on frozen scenarios in separate output directories.
All exact version and author co-reproduction checks remain required.
Phase 2 RESUME_DEC23*.md describes the additional post-hoc studies and
separate completion states. Run counts are in the current status manifest.
Only E6 has author approval for the extended 250-per-scenario full run.
Other add-on pilots are not final evidence. No real-data component.

5. DATA AND NUMERICAL TRACEABILITY
DATA_DICTIONARY.md explains identifiers and metric units; parquet_schema.csv
records representative storage types. dataset_inventory.csv records actual
scan counts and verification scope. Tables and figures map to their raw source
in checkpoint/table_figure_map.csv, audit2/manuscript_claim_ledger.csv and
phase2/e9/initial_registry.json. The final rewritten main text must have a new,
complete manifest with every display number, caption, table and abstract claim.

6. READ-ONLY CHECKS AND LIMITS
Run from bj_work: bash phase2/e9/data_package/verify_draft.sh
This verifies existing frozen source hashes, the initial seven-claim registry,
and the targeted candidate replay records. It is not a full scientific gate or
a substitute for the journal's required independent reproduction.
Do not use --require-complete until all authorised experiments are complete.
The data dictionary, archived reanalysis, core table draft, and citation checks
are preparation. No final reviewer ZIP has been declared submission-ready.
