#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../digital_twin_kidney-main"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
until test -f ../phase2/e6_pilot.exit; do sleep 5; done
if [[ $(cat ../phase2/e6_pilot.exit) != 0 ]]; then echo 'Pilot runner failed; no full summary'; exit 1; fi
../.venv311/bin/python scripts/report_e6.py --e5 ../phase2/e5_full --run ../phase2/e6_pilot
../.venv311/bin/python ../phase2/e6_planning/summarize_pilot.py
cd ..
.venv311/bin/python - <<'PY'
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
p=Path('phase2');root=Path('digital_twin_kidney-main');run=p/'e6_pilot';out=p/'BJ_E6_Pilot_Checkpoint.zip'
with ZipFile(out,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
 for f in sorted(run.rglob('*')):
  if f.is_file() and 'cache' not in f.parts: z.write(f,f.relative_to(p))
 for f in [p/'BJ_E6_Pilot_Report.md',p/'e6_pilot.log',p/'e6_pilot.exit',p/'e6_preparation_recheck.log',p/'e6_planning'/'summarize_pilot.py',p/'e6_planning'/'finish_pilot.sh',p/'e6_planning'/'BJ_E6_Analysis_Plan_Draft.md',Path('checkpoint/requirements-linux-py311.lock.txt')]: z.write(f,f.name)
 for f in sorted((root/'src'/'restest').glob('*.py')): z.write(f,f.relative_to(root))
 for name in ['scripts/run_e6.py','scripts/report_e6.py','scripts/run_e5.py','tests/test_e6_preparation.py','notes/E6_IMPLEMENTATION.md']:
  z.write(root/name,name)
 for f in sorted((root/'configs').rglob('*')):
  if f.is_file():z.write(f,f.relative_to(root))
with ZipFile(out) as z:
 assert z.testzip() is None
 print(f'Archive verified: {len(z.namelist())} entries, {out.stat().st_size:,} bytes')
PY
