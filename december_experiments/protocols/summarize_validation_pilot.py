"""Summarise available validation pilot records; always show actual completed count."""
from pathlib import Path
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
for name in ('calendar_ncv_pilot','validation_pilot'):
 files=sorted((p/name).glob('raw/*/*.parquet'))
 if not files:continue
 d=pd.concat(map(pd.read_parquet,files),ignore_index=True)
 assert not d.duplicated(['K','rep','method']).any()
 d.to_csv(p/name/'replicate_records.csv',index=False)
 for est in ['app_auc','cv_auc','auc632','auc632plus']:
  if est in d:d[est+'_error']=d[est]-d.test_auc
 for m in ['ncv','naive']:
  if m+'_lo' in d:d[m+'_width']=d[m+'_hi']-d[m+'_lo']
 metrics=[c for c in d.columns if c not in ('K','rep','method','params') and pd.api.types.is_numeric_dtype(d[c])]
 s=d.groupby(['K','method'])[metrics].agg(['mean','std','count'])
 s.columns=['_'.join(c) for c in s.columns];s=s.reset_index()
 for m in metrics:s[m+'_mcse']=s[m+'_std']/np.sqrt(s[m+'_count'])
 s.to_csv(p/name/'pilot_summary.csv',index=False)
 print(name, 'complete files',len(files),'expected',40 if name=='calendar_ncv_pilot' else 20)
