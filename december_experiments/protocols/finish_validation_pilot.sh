#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../bj_extensions"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
until test -e ../phase2/validation_pilot.exit; do sleep 30; done
[[ $(cat ../phase2/validation_pilot.exit) == 0 ]] || exit 1
../.venv311/bin/python scripts/bj_validation_extend.py --prior ../phase2/validation_pilot --out ../phase2/validation_pilot_extend
