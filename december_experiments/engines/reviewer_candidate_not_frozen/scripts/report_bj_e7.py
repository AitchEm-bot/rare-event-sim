"""E7 archived-result reference AP/lift co-reporting (no simulation)."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();src=a.source.resolve();out=a.out.resolve()
 if out==src or out.is_relative_to(src):p.error('Use separate output')
 out.mkdir(parents=True,exist_ok=True);truth=src/'summary_truth.csv';est=src/'summary_estimates.csv'
 t=pd.read_csv(truth);e=pd.read_csv(est);q=t[(t.strategy=='true')&(t.horizon==30)&t.metric.isin(['auroc','auprc','prevalence'])].copy();keys=['scenario','horizon','method']
 assert not q.duplicated(keys+['metric']).any();assert q.scenario.nunique()==50 and len(q)==50*6*3
 z=q.pivot(index=keys,columns='metric',values=['mean','sd','mcse_mean','n']);z.columns=['_'.join(k) for k in z.columns];z=z.reset_index()
 assert z.mean_prevalence.gt(0).all() and z.sd_prevalence.eq(0).all();assert z.groupby('scenario').mean_prevalence.nunique().eq(1).all()
 assert z.n_auroc.eq(z.n_auprc).all() and z.n_auprc.eq(z.n_prevalence).all()
 z['reference_lift']=z.mean_auprc/z.mean_prevalence;z['reference_lift_sd']=z.sd_auprc/z.mean_prevalence;z['reference_lift_mcse']=z.mcse_mean_auprc/z.mean_prevalence
 # Native within-study prevalence differs by split/fold, so don't assign internal lift based on reference denominator.
 s=e[(e.horizon==30)&e.metric.isin(['auroc','auprc'])&e.strategy.isin(['apparent','cv'])].copy();assert not s.duplicated(keys+['metric','strategy']).any()
 s=s.pivot(index=keys,columns=['metric','strategy'],values=['mean_est','bias','mcse_bias']);s.columns=['_'.join(k) for k in s.columns];s=s.reset_index();z=z.merge(s,on=keys,validate='one_to_one');assert len(z)==300
 z.to_csv(out/'reference_auroc_auprc_lift_h30.csv',index=False)
 core=z[z.scenario.isin(['core_K5','core_K10','core_K20','core_K40'])].copy();core['K']=core.scenario.str.extract(r'K(\d+)').astype(int);core.sort_values(['K','method']).to_csv(out/'candidate_core_table.csv',index=False)
 rows=[]
 for scenario,g in z.groupby('scenario'):
  def tops(c):return '|'.join(sorted(g.loc[np.isclose(g[c],g[c].max(),rtol=0,atol=1e-12),'method']))
  a,b,c=tops('mean_auroc'),tops('mean_auprc'),tops('reference_lift');assert b==c
  rows.append(dict(scenario=scenario,auroc_top=a,auprc_top=b,lift_top=c,top_changes=a!=b,top_mean_AUROC=g.mean_auroc.max(),top_mean_AUPRC=g.mean_auprc.max(),weighted_landmark_prevalence=g.mean_prevalence.iloc[0]))
 r=pd.DataFrame(rows);r.to_csv(out/'descriptive_top_method_changes.csv',index=False)
 meta={'source_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [truth,est]},'rows':len(z),'scenarios':int(z.scenario.nunique()),'horizon':30,'top_mean_changes':int(r.top_changes.sum()),'reference_prevalence_constant':True,'reference_only_lift':True};(out/'verification.json').write_text(json.dumps(meta,indent=2))
 print(json.dumps(meta,indent=2));print(r[r.scenario.str.startswith('core_K')].to_string(index=False));print(core[['K','method','mean_auroc','mean_auprc','reference_lift']].sort_values(['K','method']).to_string(index=False))
if __name__=='__main__':main()
