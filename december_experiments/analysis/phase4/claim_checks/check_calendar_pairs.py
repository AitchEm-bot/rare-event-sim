from pathlib import Path
import pandas as pd
import numpy as np
import pyarrow.dataset as ds
p=Path(__file__).resolve().parent;root=p.parents[1]/'digital_twin_kidney-main'
rows=[]
for k in [5,10,20,40]:
 fs=sorted((root/'results/full/raw'/f'core_K{k}').glob('rep_*.parquet'))
 f=(ds.field('horizon')==30)&(ds.field('strategy')=='true')&ds.field('metric').isin(['auroc','auprc'])&ds.field('method').isin(['calendar','lr'])
 d=ds.dataset([str(x) for x in fs],format='parquet').to_table(columns=['rep','method','metric','value'],filter=f).to_pandas()
 for m,z in d.groupby('metric'):
  w=z.pivot(index='rep',columns='method',values='value').dropna();v=w.calendar-w.lr; n=len(v)
  assert n==len(fs)
  rows.append(dict(K=k,metric=m,n=n,higher=int((v>0).sum()),tie=int((v==0).sum()),lower=int((v<0).sum()),higher_fraction=(v>0).mean(),difference_mean=v.mean(),difference_mcse=v.std(ddof=1)/np.sqrt(n)))
out=pd.DataFrame(rows);out.to_csv(p/'calendar_pairs.csv',index=False);print(out.to_string(index=False))
