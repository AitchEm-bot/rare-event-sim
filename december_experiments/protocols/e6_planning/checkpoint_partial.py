from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import json,sys,hashlib
p=Path('phase2');run=p/'e6_pilot';repo=Path('digital_twin_kidney-main')
files=sorted((run/'raw').glob('*/rep_*.parquet')); n=len(files); spec=json.loads((run/'run_spec.json').read_text())
assert all(hashlib.sha256((repo/f).read_bytes()).hexdigest()==v for f,v in spec['source_sha256'].items())
out=p/f'BJ_E6_Resumable_{n}_of_300.zip'
with ZipFile(out,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
 for f in files+[run/'run_spec.json',p/'e6_pilot.log',p/'e6_preparation_recheck.log']:
  z.write(f,f.relative_to(p))
 for f in sorted((repo/'src/restest').glob('*.py')):z.write(f,f.relative_to(repo))
 for name in ['scripts/run_e6.py','scripts/report_e6.py','scripts/run_e5.py','tests/test_e6_preparation.py','notes/E6_IMPLEMENTATION.md']:
  z.write(repo/name,name)
 for f in sorted((repo/'configs').rglob('*')):
  if f.is_file():z.write(f,f.relative_to(repo))
 for f in [p/'e6_planning'/'summarize_pilot.py',p/'e6_planning'/'finish_pilot.sh',p/'e6_planning'/'BJ_E6_Analysis_Plan_Draft.md',Path('checkpoint/requirements-linux-py311.lock.txt')]:z.write(f,f.name)
 z.writestr('CHECKPOINT_STATUS.md',f'# Incomplete E6 pilot\n\nCaptured {n}/300 atomic replicate files, frozen run spec, code and logs. Do not interpret incomplete pilot. To resume, restore the E5 full checkpoint and the locked environment, then execute `python scripts/run_e6.py --e5 PATH_TO_E5_FULL --out PATH_TO_E6_PILOT --workers 4 --approved-pilot --resume`. Use an isolated output directory with no prior exit sentinel. Reference cache is regenerable. Once complete, run report_e6.py and then supplemental summary. The original E5 results and source signature are unchanged.\n')
with ZipFile(out) as z:assert z.testzip() is None
print(out.resolve(),n,out.stat().st_size)
