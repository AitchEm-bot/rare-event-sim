#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../digital_twin_kidney-main"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
until test -f ../phase2/e6_full.exit; do sleep 15; done
[[ $(cat ../phase2/e6_full.exit) == 0 ]] || exit 1
../.venv311/bin/python scripts/report_e6_full.py --e5 ../phase2/e5_full --pilot ../phase2/e6_pilot --run ../phase2/e6_full
