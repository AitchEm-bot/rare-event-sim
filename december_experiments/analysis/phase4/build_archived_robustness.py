"""Exploratory, paired robustness audit of archived original H30 scenarios.
Not the final E2 prespecified five-variant/held-out gate.
"""
from pathlib import Path
import numpy as np,pandas as pd,pyarrow.dataset as ds,yaml
R=Path(__file__).resolve().parents[1];repo=R/'digital_twin_kidney-main';out=R/'phase4';rows=[]
cfg=yaml.safe_load((repo/'configs/grid.yaml').read_text())
def row(s,claim,v,expected_positive=True,eligible=True,notes=''):
 v=np.asarray(v,float);v=v[np.isfinite(v)]
 a=float(np.mean(v)) if len(v) else np.nan;se=float(np.std(v,ddof=1)/np.sqrt(len(v))) if len(v)>1 else np.nan
 verdict='not assessed' if not eligible or not np.isfinite(se) else ('holds' if a>2*se else 'reverses' if a< -2*se else 'within 2 MCSE')
 rows.append(dict(scenario=s['name'],family=s['block'],N=s.get('overrides',{}).get('cohort',{}).get('n_patients',200),K=s['overrides']['cohort']['n_events'],claim=claim,n=len(v),mean_signed_difference=a,mcse=se,status=verdict,notes=notes))
for s in cfg['scenarios']:
 name=s['name'];n=s.get('n_sim',cfg['defaults']['n_sim']);files=sorted((repo/'results/full/raw'/name).glob('rep_*.parquet'));assert len(files)==n,(name,len(files),n)
 d=ds.dataset([str(f) for f in files],format='parquet').to_table(columns=['rep','method','strategy','metric','value','true','ci_lo','ci_hi'],filter=(ds.field('horizon')==30)&ds.field('strategy').isin(['true','apparent','cv','mon_true'])&ds.field('metric').isin(['auroc','auprc','sens','fa_py'])).to_pandas()
 assert not d.duplicated(['rep','method','strategy','metric']).any();assert d.rep.nunique()==n
 z=d.pivot(index='rep',columns=['method','strategy','metric'],values='value')
 for m in ['lr','lgbm']:
  row(s,m+': positive apparent AUROC optimism',z[m,'apparent','auroc']-z[m,'true','auroc'])
  row(s,m+': CV reduces absolute AUROC error vs apparent',(z[m,'apparent','auroc']-z[m,'true','auroc']).abs()-(z[m,'cv','auroc']-z[m,'true','auroc']).abs())
  row(s,'calendar exceeds '+m+' reference AUROC',z['calendar','true','auroc']-z[m,'true','auroc'])
  row(s,'calendar exceeds '+m+' reference AP',z['calendar','true','auprc']-z[m,'true','auprc'])
  v=d[(d.method==m)&(d.strategy=='cv')&(d.metric=='auroc')].dropna(subset=['true','ci_lo','ci_hi'])
  row(s,m+': pooled CV coverage below 95%',.95-((v.true>=v.ci_lo)&(v.true<=v.ci_hi)).astype(float),notes='Coverage conditional on defined interval; MCSE not a clinical confidence interval')
 for m in ['lr','hybrid','lgbm']:
  cb=z['cusum','mon_true','fa_py'].mean();mb=z[m,'mon_true','fa_py'].mean();gate=.49<=cb<=.51 and .45<=mb<=.58
  row(s,'CUSUM exceeds '+m+' reference sensitivity (native)',z['cusum','mon_true','sens']-z[m,'mon_true','sens'],eligible=gate,notes=f'mean FA burden CUSUM={cb:.6f}, {m}={mb:.6f}; original native rule; mean burden gate={gate}')
 print(name,flush=True)
d=pd.DataFrame(rows);d.to_csv(out/'archived_robustness_cells.csv',index=False)
g=d.groupby(['claim','status']).size().unstack(fill_value=0)
g.to_csv(out/'archived_robustness_overview.csv');print(g.to_string())
f=d.groupby(['claim','family','status']).size().unstack(fill_value=0);f.to_csv(out/'archived_robustness_by_family.csv')
