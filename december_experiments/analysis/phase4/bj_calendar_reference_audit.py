"""Reference AUROC's dependence on sign in one-feature calendar logistic model."""
from pathlib import Path
import pyarrow.dataset as ds,pandas as pd,numpy as np
p=Path(__file__).resolve().parent;r=p.parent/'digital_twin_kidney-main'/'results';rows=[]
for source,names in [('full',['core_K5','core_K10','core_K20','core_K40']),('review',[f'timing{t}_K{k}' for t in ('50','flat') for k in (5,20,40)])]:
 for name in names:
  files=list((r/source/'raw'/name).glob('rep_*.parquet'))
  d=ds.dataset([str(f) for f in files],format='parquet').to_table(columns=['rep','value'],filter=(ds.field('horizon')==30)&(ds.field('method')=='calendar')&(ds.field('strategy')=='true')&(ds.field('metric')=='auroc')).to_pandas()
  v=d.value;assert len(v)==len(files) and d.rep.nunique()==len(v)
  rows.append(dict(scenario=name,n=len(v),mean=v.mean(),sd=v.std(ddof=1),min=v.min(),max=v.max(),n_above_chance=int((v>.500000001).sum()),n_below_chance=int((v<.499999999).sum()),n_near_chance=int((abs(v-.5)<=1e-9).sum()),n_unique_rounded_8=v.round(8).nunique()))
out=pd.DataFrame(rows);out.to_csv(p/'calendar_archived_sign_distribution.csv',index=False);print(out.to_string(index=False))
