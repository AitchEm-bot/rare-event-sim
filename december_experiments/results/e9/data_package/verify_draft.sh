#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
.venv311/bin/python phase2/e9/verify_checkpoint.py
.venv311/bin/python phase2/e9/check_initial_registry.py
# Comparison writes only the independent audit output, not frozen raw data.
.venv311/bin/python phase2/e9/candidate_replay/compare.py
