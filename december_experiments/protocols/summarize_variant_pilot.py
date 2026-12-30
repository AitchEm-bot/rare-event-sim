"""Variant pilot analysis from saved atomic outputs; no inference across unfinished cells."""
from pathlib import Path
import numpy as np,pandas as pd,json
p=Path(__file__).resolve().parent/'e1_e2_e8_pilot'
spec=json.loads((p/'run_spec.json').read_text());rows=[];monitor=[];diag=[];event_stats=[]
for cfg in spec['configs']:
 name=cfg['scenario']['name'];family=cfg['scenario']['block'];k=cfg['cohort']['n_events']
 for rep in range(1,11):
  paths={x:p/x/name/f'rep_{rep:04d}.parquet' for x in ('raw','monitor','diagnostics')}
  if family=='base':paths['events']=p/'events'/name/f'rep_{rep:04d}.parquet'
  if not all(x.is_file() for x in paths.values()):continue
  raw=pd.read_parquet(paths['raw']);mon=pd.read_parquet(paths['monitor']);dg=pd.read_parquet(paths['diagnostics'])
  assert raw.rep.eq(rep).all() and raw.scenario.eq(name).all()
  q=raw[(raw.horizon==30)&(raw.strategy=='true')&raw.metric.isin(['auroc','auprc','prevalence'])]
  z=q.pivot(index='rep',columns=['method','metric'],values='value')
  for m in ('lr','lgbm','hybrid','cusum','calendar','rcv'):
   a=z[m,'auroc'].iloc[0];ap=z[m,'auprc'].iloc[0];prev=z[m,'prevalence'].iloc[0]
   rows.append(dict(scenario=name,family=family,K=k,rep=rep,method=m,auroc=a,auprc=ap,lift=ap/prev,auc_minus_calendar=a-z['calendar','auroc'].iloc[0],ap_minus_calendar=ap-z['calendar','auprc'].iloc[0]))
  monitor.append(mon);diag.append(dg)
  if 'events' in paths:
   ev=pd.read_parquet(paths['events'])
   for key,x in ev.groupby(['method','start_day','episode_rule','window']):
    r=dict(scenario=name,K=k,rep=rep,method=key[0],start_day=key[1],episode_rule=key[2],window=key[3],n_caught_retained=len(x))
    for m in ('onset_to_A','A_to_B','B_to_diagnosis','diagnosis_lead','alarm_minus_onset','headroom_fraction','alarm_before_B'):
     ok=x[m].notna()
     r[m+'_mean']=np.average(x.loc[ok,m],weights=x.loc[ok,'weight']) if ok.any() else np.nan
     r[m+'_defined_share']=np.average(ok,weights=x.weight)
    event_stats.append(r)
def summarize(d,keys,path):
 metrics=[c for c in d if c not in keys+['rep'] and pd.api.types.is_numeric_dtype(d[c])]
 z=d.groupby(keys)[metrics].agg(['mean','std','count']);z.columns=['_'.join(c) for c in z.columns];z=z.reset_index()
 for m in metrics:z[m+'_mcse']=z[m+'_std']/np.sqrt(z[m+'_count'])
 z.to_csv(path,index=False)
d=pd.DataFrame(rows);m=pd.concat(monitor,ignore_index=True);g=pd.concat(diag,ignore_index=True);e=pd.DataFrame(event_stats)
for name,df,keys in [('landmark',d,['scenario','family','K','method']),('monitor',m,['scenario','family','K','method','start_day','episode_rule','window']),('reactivity',g,['scenario','family','K']),('caught_event',e,['scenario','K','method','start_day','episode_rule','window'])]:
 if len(df):df.to_csv(p/f'{name}_replicates.csv',index=False);summarize(df,keys,p/f'{name}_summary.csv')
n=d[['scenario','rep']].drop_duplicates().groupby('scenario').size().reindex([c['scenario']['name'] for c in spec['configs']],fill_value=0)
n.rename('completed').to_csv(p/'completion.csv')
print(f'Complete replicate bundles: {n.sum()} / 240. Fully observed scenarios: {(n==10).sum()} / 24. Pilot only.')
