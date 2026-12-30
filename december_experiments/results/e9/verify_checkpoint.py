"""Integrity and completion inventory for frozen research runs; not a scientific validity gate."""
from pathlib import Path
import json,hashlib,sys,argparse
ROOT=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser();p.add_argument('--require-complete',action='store_true');a=p.parse_args()
runs=[('e5_full','digital_twin_kidney-main',3500),('e6_pilot','digital_twin_kidney-main',300),('e6_full','digital_twin_kidney-main',1500),('e1_e2_e8_pilot','bj_extensions',240),('e4/pilot','bj_fixed_grid',40),('new_monitor_pilot','bj_extensions',130),('validation_pilot','bj_extensions',20),('calendar_ncv_pilot','bj_extensions',40)]
bad=0
extension_spec=ROOT/'phase2/validation_pilot_extend/run_spec.json'
if extension_spec.exists() or a.require_complete:
 runs.append(('validation_pilot_extend','bj_extensions',20))
for name,repo,n in runs:
 base=ROOT/'phase2'/name
 path=base/'run_spec.json'
 if not path.exists():path=base/'source_spec.json'
 try:
  spec=json.loads(path.read_text());hashes=spec.get('source_sha256',spec.get('sha256',spec if path.name=='source_spec.json' else {}))
  for f,expected in hashes.items():
   if (ROOT/repo/f).exists():got=hashlib.sha256((ROOT/repo/f).read_bytes()).hexdigest()
   else:got='MISSING'
   if got!=expected:bad+=1;print('SOURCE MISMATCH',name,f,got,expected)
  files=list(base.glob('raw/*/rep_*.parquet'))
  nvalid=len(files)
  if name=='validation_pilot_extend':
   prior=ROOT/'phase2/validation_pilot/run_spec.json'
   if spec.get('prior_spec_sha256')!=hashlib.sha256(prior.read_bytes()).hexdigest():
    bad+=1;print('PRIOR SPEC MISMATCH',name)
   if (spec.get('B'),spec.get('R'),spec.get('first_rep'),spec.get('last_rep'))!=(30,3,6,10):
    bad+=1;print('EXTENSION PARAMETER MISMATCH',name)
   allowed={(f'K{k}',f'rep_{r:04d}.parquet') for k in [5,10,20,40] for r in range(6,11)}
   ids={(f.parent.name,f.name) for f in files}
   if not ids<=allowed or len(ids)!=len(files):
    bad+=1;print('EXTENSION INVALID IDS',name)
  if name=='e1_e2_e8_pilot':
   nvalid=sum(all((base/t/f.parent.name/f.name).exists() for t in (['monitor','diagnostics','events'] if f.parent.name.startswith('bj_base_') else ['monitor','diagnostics'])) for f in files)
  print(name,'atomic raw records',len(files),'complete bundles',nvalid,'target',n,'checked hashes',len(hashes))
  if len(files)>n or (a.require_complete and nvalid!=n):bad+=1
 except Exception as ex:bad+=1;print('ERROR',name,ex)
print('Integrity errors:',bad)
sys.exit(bool(bad))
