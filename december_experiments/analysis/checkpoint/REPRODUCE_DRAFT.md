# Reproducibility instructions (Phase 1 working draft)

Use the original main archive at commit 31da0948ff5a1d10590c6fd8db919a64e618c430. Preserve its raw records unchanged. Run below from an extracted working copy, not from archival data. The archived project used Windows Python 3.11.9; the audit used Linux Python 3.11.9 with all original direct pins, plus the resolved transitive dependencies in the accompanying Linux lock file. The report rebuild was first run under Python 3.12.16 with the same direct pins. Reproducing the original Windows floating-point environment remains outstanding.

## 1. Install and test

Create a Python 3.11.9 virtual environment. Activate it and run:

    python -m pip install -r requirements.txt
    python -m pytest -q

For Linux, the attached requirements-linux-py311.lock.txt captures the audit's clean environment; it is not represented as the original Windows freeze.

## 2. Reviewer path: rebuild archived results without retraining

    python scripts/make_report.py --run results/full
    python scripts/paper_assets.py --no-summarise --paper path/to/disposable/paper_copy
    python scripts/text_numbers.py
    python scripts/misleading_claims.py
    python scripts/review_report.py
    python scripts/review_assets.py
    python scripts/harmonised_report.py
    python scripts/revision2_assets.py

Make the disposable paper copy before the second command: that script rewrites its main.tex. Do not add --fill when the current paper must remain unchanged. Main figures are rebuilt by make_report.py; some example or utility outputs have additional generating scripts, see the map. The utility checks and independent truth-cohort simulations are not included in the stored-record-only commands. Existing utility inputs were reused. Check numerical output, not PDF bytes containing generation metadata.

## 3. Full simulation and reduced runs

The existing runner supports an unchanged scenario configuration with a replicate-count override and a separate output folder.

    python scripts/run_scenario.py --smoke --out results/audit_smoke
    python scripts/run_grid.py --reps 10 --workers 2 --out results/audit_reduced
    python scripts/make_report.py --run results/audit_reduced

The full-sized reduced grid still contains 500 model-fitting replicates and 50 reference cohorts; it has not been timed or run end to end in this audit. Smoke tests and five original-sized exact-seed spot checks have run. Never run a reduced grid against results/full. The review grid uses scripts/review_run.py and currently requires a separate documented reduced reviewer path.

Published historical runtime: main grid about 21.4 hours on 14 workers; review about 17 hours on 14 workers (repository README). Per-method historical timing is in results/full/tables/summary_timing.csv. Actual replay times for this Linux environment are supplied separately; they are not full-run benchmarks.

Development RNG: numpy SeedSequence(seed, spawn_key=(rep,)) with a separate child for evaluation; independent reference cohort uses TEST_SPAWN_KEY. These are implemented in src/restest/data.py and runner.py. Do not change seeds to achieve agreement.

## 4. Audit tools (run from repository root)

Copy the audit Python scripts to a separate directory. Example:

    python path/to/check_original_records.py . path/to/audit_output
    python path/to/spot_check.py . path/to/spot_output

The latter selects five original replicates with random.Random(20261222), regenerates each reference cohort and compares original scientific records only, excluding wall-clock timings. Additional outputs of later code are not treated as historical original rows. Inspect the difference CSVs; do not silently allow cross-platform deviations.

The report comparison script expects the original snapshot of tables under audit_output/original_tables/{full,review,harmonised,revision2}, and the previously formatted manuscript source (main.tex and appendices.tex). See script arguments.
