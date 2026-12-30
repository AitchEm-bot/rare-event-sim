"""Read-only verification of original records; no simulated patients generated."""
from pathlib import Path
import json, sys, hashlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml
R=Path(sys.argv[1]).resolve()
O=Path(sys.argv[2]).resolve()
keys=['scenario','rep','horizon','method','strategy','metric']
vals=['value','true','true_alt','ci_lo','ci_hi']
results={}
for run, grid in [('full','grid.yaml'),('review','grid_review.yaml')]:
    spec=yaml.safe_load((R/'configs'/grid).read_text())
    expected={s['name']:int(s.get('n_sim',spec['defaults']['n_sim'])) for s in spec['scenarios']}
    paths={p.name:p for p in (R/'results'/run/'raw').iterdir() if p.is_dir()}
    problems=[]
    for name,n in expected.items():
        found={p.name for p in paths.get(name,R/'_not_present').glob('rep_*.parquet')}
        exp={f'rep_{i:04d}.parquet' for i in range(1,n+1)}
        if found!=exp: problems.append({'scenario':name,'missing':sorted(exp-found),'extra':sorted(found-exp)})
    results[run]={'expected_scenarios':len(expected),'expected_replicates':sum(expected.values()),'present_replicates':sum(len(list(p.glob('rep_*.parquet'))) for p in paths.values()),'extra_scenarios':sorted(set(paths)-set(expected)), 'problems':problems}
    print(run,results[run],flush=True)
full=R/'results/full/raw'; rev=R/'results/review/raw'
paired=[]; ledger=[]
for d in sorted(full.iterdir()):
    if not (rev/d.name).is_dir(): continue
    old_paths=sorted(d.glob('rep_*.parquet')); new_paths={p.name:p for p in (rev/d.name).glob('rep_*.parquet')}
    counts={'scenario':d.name,'replicates':0,'records':0,'missing':0,'duplicate_keys':0,**{f'diff_{c}':0 for c in vals}}
    core=[]
    for p in old_paths:
        if p.name not in new_paths: continue
        a=pq.read_table(p).to_pandas(); b=pq.read_table(new_paths[p.name]).to_pandas()
        a=a[a.strategy!='_timing']
        counts['replicates']+=1; counts['records']+=len(a)
        counts['duplicate_keys']+=int(a.duplicated(keys).sum()+b.duplicated(keys).sum())
        if a.duplicated(keys).any() or b.duplicated(keys).any(): raise ValueError(f'duplicate keys {p}')
        joined=a.merge(b,on=keys,how='left',suffixes=('_o','_n'),indicator=True,validate='one_to_one')
        counts['missing']+=int((joined._merge!='both').sum())
        for c in vals:
            x=joined[c+'_o'].to_numpy();y=joined[c+'_n'].to_numpy()
            counts[f'diff_{c}']+=int((~((x==y)|(np.isnan(x)&np.isnan(y)))).sum())
        if d.name.startswith('core_'):
            core.append(a[(a.horizon==30) & ((a.metric=='auroc')&(a.strategy.isin(['true','cv','apparent'])) | ((a.strategy=='mon_true')&(a.metric=='sens')) | ((a.method=='_meta')&a.metric.isin(['n_pos_instances','n_instances'])))])
    paired.append(counts);print('paired',counts,flush=True)
    if core:
        a=pd.concat(core,ignore_index=True)
        def add(claim,value,n,source):
            ledger.append({'scenario':d.name,'claim':claim,'value':float(value),'n':int(n),'source':source})
        au=a[(a.strategy=='true')&(a.metric=='auroc')].pivot(index='rep',columns='method',values='value')
        add('calendar strictly above LR',(au.calendar>au.lr).mean(),len(au),f'{d.name}: true/auroc/H30, calendar > lr paired')
        for m in ['calendar','lr','lgbm','hybrid','cusum','rcv']:
            add(f'{m} mean reference AUROC',au[m].mean(),au[m].count(),f'{d.name}: true/auroc/H30/{m}')
        cv=a[(a.strategy=='cv')&(a.metric=='auroc')&(a.method=='lr')].value
        for q in [0.025,0.975]: add(f'LR CV AUROC q{q}',cv.quantile(q),cv.count(),f'{d.name}: cv/auroc/H30/lr')
        for m in ['lr','lgbm']:
            x=a[(a.method==m)&(a.strategy=='apparent')&(a.metric=='auroc')]
            add(f'{m} apparent optimism',(x.value-x.true).mean(),len(x),f'{d.name}: apparent/auroc/H30/{m}: mean(value-true)')
        for m in ['lr','lgbm','hybrid','cusum','rcv']:
            x=a[(a.method==m)&(a.strategy=='mon_true')&(a.metric=='sens')].value
            add(f'{m} prodrome sensitivity',x.mean(),x.count(),f'{d.name}: mon_true/sens/H30/{m}')
        for metric in ['n_pos_instances','n_instances']:
            x=a[(a.method=='_meta')&(a.metric==metric)].value
            add(f'mean {metric}',x.mean(),x.count(),f'{d.name}: _meta/{metric}/H30')
pd.DataFrame(paired).to_csv(O/'paired_record_check.csv',index=False)
pd.DataFrame(ledger).to_csv(O/'initial_number_ledger.csv',index=False)
(O/'inventory.json').write_text(json.dumps(results,indent=2))
