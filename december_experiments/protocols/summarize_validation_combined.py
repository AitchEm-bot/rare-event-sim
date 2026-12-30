"""Combine the two predeclared validation stages without pooling duplicated reps."""
from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
parts=[]
for name in ('validation_pilot','validation_pilot_extend'):
    files=sorted((p/name).glob('raw/*/*.parquet'))
    if not files: continue
    data=pd.concat(map(pd.read_parquet,files),ignore_index=True)
    assert data.rep.between(*( (1,5) if name=='validation_pilot' else (6,10))).all()
    parts.append(data)
if not parts: raise SystemExit('No records')
d=pd.concat(parts,ignore_index=True)
assert not d.duplicated(['K','rep','method']).any()
for est in ('app_auc','cv_auc','auc632','auc632plus'):
    if est in d: d[est+'_error']=d[est]-d.test_auc
for m in ('ncv','naive'):
    if m+'_lo' in d: d[m+'_width']=d[m+'_hi']-d[m+'_lo']
out=p/'validation_combined';out.mkdir(exist_ok=True)
d.to_csv(out/'replicate_records.csv',index=False)
metrics=[c for c in d if c not in ('K','rep','method','params') and pd.api.types.is_numeric_dtype(d[c])]
s=d.groupby(['K','method'])[metrics].agg(['mean','std','count'])
s.columns=['_'.join(c) for c in s.columns];s=s.reset_index()
for m in metrics:s[m+'_mcse']=s[m+'_std']/np.sqrt(s[m+'_count'])
s.to_csv(out/'pilot_summary.csv',index=False)
counts=d.groupby(['K','method']).rep.nunique().rename('completed_reps').reset_index()
counts['planned_reps']=10
counts.to_csv(out/'completion.csv',index=False)
print(counts.to_string(index=False))
