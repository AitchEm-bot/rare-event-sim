#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../bj_extensions"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
until test -e ../phase2/e1_e2_e8_pilot.exit; do sleep 30; done
if [[ $(cat ../phase2/e1_e2_e8_pilot.exit) != 0 ]]; then
  ../.venv311/bin/python scripts/prewarm_variant_cache.py
  ../.venv311/bin/python scripts/run_bj_variant_pilot.py --out ../phase2/e1_e2_e8_pilot --workers 3 --resume
fi
../.venv311/bin/python ../phase2/summarize_variant_pilot.py
