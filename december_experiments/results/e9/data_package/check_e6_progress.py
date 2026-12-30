"""Validate a snapshot of committed E6 raw files, not scientific conclusions."""
import json
from pathlib import Path
import pandas as pd
import pyarrow.parquet as pq
from datetime import datetime
ROOT=Path(__file__).resolve().parents[3]
base=ROOT/'phase2/e6_full'
spec=json.loads((base/'run_spec.json').read_text())
n=int(spec['replicates'])
rows=[];errors=[]
key=['scenario','rep','pair','strategy','rule','window','metric','protocol']
for name in sorted(p.name for p in (base/'raw').iterdir() if p.is_dir()):
    files=sorted((base/'raw'/name).glob('rep_*.parquet'))
    seen=set()
    for file in files:
        rep=int(file.stem.split('_')[1])
        try:
            d=pq.read_table(file,columns=key+['interval_defined','n_defined']).to_pandas()
            if rep in seen or not 1<=rep<=n:raise ValueError('invalid replicate ID')
            if len(d)!=28 or d.duplicated(key).any() or set(d.rep)!={rep} or set(d.scenario)!={name}:raise ValueError('record identity/row count')
            if not d.interval_defined.all() or not (d.n_defined>0).all():raise ValueError('undefined interval; inspect')
            seen.add(rep)
        except Exception as e:errors.append({'scenario':name,'rep':rep,'reason':str(e)})
    rows.append({'scenario':name,'completed_valid':len(seen),'target':n,'missing':n-len(seen),'raw_files':len(files)})
out=Path(__file__).resolve().parent
pd.DataFrame(rows).to_csv(out/'e6_progress_inventory.csv',index=False)
(out/'e6_progress_errors.json').write_text(json.dumps({'checked_at':datetime.now().isoformat(),'errors':errors},indent=2))
print(pd.DataFrame(rows).to_string(index=False))
print('valid',sum(r['completed_valid'] for r in rows),'errors',len(errors))
if errors:raise SystemExit(1)
