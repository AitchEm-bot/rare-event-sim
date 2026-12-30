"""Paired raw-record descriptive comparisons for the four core E7 scenarios."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
import pyarrow.dataset as ds

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--raw',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();rows=[];pairs=[('lr','calendar'),('hybrid','calendar'),('hybrid','lr')]
 for k,n in [(5,1000),(10,500),(20,500),(40,500)]:
  name=f'core_K{k}';files=sorted((a.raw/name).glob('rep_*.parquet'));assert len(files)==n
  d=ds.dataset([str(f) for f in files],format='parquet').to_table(columns=['scenario','rep','horizon','method','strategy','metric','value'],filter=(ds.field('horizon')==30)&(ds.field('strategy')=='true')&ds.field('metric').isin(['auroc','auprc','prevalence'])).to_pandas()
  assert len(d)==n*6*3 and not d.duplicated(['scenario','rep','method','metric']).any();assert d.rep.nunique()==n
  z=d.pivot(index='rep',columns=['method','metric'],values='value')
  for left,right in pairs:
   for metric in ['auroc','auprc','lift']:
    v=(z[(left,'auprc')]/z[(left,'prevalence')]-z[(right,'auprc')]/z[(right,'prevalence')]) if metric=='lift' else z[(left,metric)]-z[(right,metric)]
    assert np.isfinite(v).all();rows.append(dict(scenario=name,K=k,pair=left+'-'+right,metric=metric,n=n,mean_paired_difference=v.mean(),mcse=v.std(ddof=1)/np.sqrt(n),proportion_left_higher=(v>0).mean(),proportion_tied=(v==0).mean()))
 out=pd.DataFrame(rows);out.to_csv(a.out/'core_paired_reference_differences.csv',index=False);print(out.to_string(index=False))
if __name__=='__main__':main()
