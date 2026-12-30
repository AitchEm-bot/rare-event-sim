"""Re-express archival native monitoring and harmonised algorithm sensitivity.
Post hoc: read-only aggregation of original per-replicate parquet outputs. No fits.
Usage: python analyze_r1_original.py --original <original repo root> --out <new folder>
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--original',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
ROOT=a.original.resolve(); OUT=a.out.resolve(); OUT.mkdir(exist_ok=True,parents=True)
assert ROOT not in OUT.parents and ROOT!=OUT
columns=['scenario','rep','horizon','method','strategy','metric','value','true_alt']
rows=[]; contrasts=[]
for run,strats in [('full',['mon_true']),('harmonised',['native@0.5','run@0.5'])]:
    fs=[]; expected=0
    for k in [5,10,20,40]:
        f=sorted((ROOT/'results'/run/'raw'/f'core_K{k}').glob('rep_*.parquet'))
        expected_reps=1000 if k==5 else 500
        assert len(f)==expected_reps,(run,k,len(f))
        assert {int(x.stem[4:]) for x in f}==set(range(1,expected_reps+1)),(run,k)
        fs.extend(f); expected+=expected_reps
    d=ds.dataset([str(x) for x in fs],format='parquet').to_table(columns=columns).to_pandas()
    d=d[(d.horizon==30)&(d.strategy.isin(strats))&(d.method.isin(['lr','cusum']))&(d.metric.isin(['sens','burden_py','fa_py','lead']))].copy()
    d['K']=d.scenario.str.extract(r'_K(\d+)$').astype(int)
    assert len(d)==expected*2*4*len(strats) and not d.duplicated(['scenario','rep','method','strategy','metric']).any()
    for window,col in [('prodrome_locked','value'),('study','true_alt')]:
        q=d.pivot(index=['K','rep','strategy'],columns=['method','metric'],values=col).reset_index()
        q.columns=['_'.join([str(y) for y in x]).rstrip('_') for x in q.columns]
        assert q[['lr_sens','cusum_sens','lr_burden_py','cusum_burden_py']].notna().all().all()
        q['sensitivity_gap']=q.lr_sens-q.cusum_sens
        q['burden_gap']=q.lr_burden_py-q.cusum_burden_py
        for (k,strat),g in q.groupby(['K','strategy']):
            row=dict(source=run,window=window,K=k,strategy=strat,n=len(g),
                     cusum_reset=strat!='run@0.5',episode_definition='each' if strat!='run@0.5' else 'consecutive')
            for var in [x for x in q.columns if x not in ['K','rep','strategy']]:
                row[var]=g[var].mean(); row[var+'_mcse']=g[var].sem(); row[var+'_n']=g[var].count()
            rows.append(row)
        if run=='harmonised':
            for k,g in q.groupby('K'):
                left=g[g.strategy=='native@0.5'].set_index('rep')
                right=g[g.strategy=='run@0.5'].set_index('rep')
                assert left.index.is_unique and right.index.is_unique and set(left.index)==set(right.index)
                c=right[['cusum_sens','cusum_burden_py','sensitivity_gap','burden_gap']]-left[['cusum_sens','cusum_burden_py','sensitivity_gap','burden_gap']]
                # LR alarm/threshold method is identical across harmonised native and run.
                assert np.allclose(left.lr_sens,right.lr_sens) and np.allclose(left.lr_burden_py,right.lr_burden_py)
                r=dict(source=run,window=window,K=k,n=len(c),contrast='nonreset_run_minus_reset_each')
                for col2 in c.columns:
                    r[col2+'_change']=c[col2].mean();r[col2+'_change_mcse']=c[col2].sem()
                contrasts.append(r)
summary=pd.DataFrame(rows)
summary.to_csv(OUT/'r1_original_native_harmonised_summary.csv',index=False)
summary[(summary.source=='full')&(summary.window=='study')].to_csv(OUT/'r1_table3a_native_study.csv',index=False)
summary[(summary.source=='harmonised')&(summary.window=='study')].to_csv(OUT/'r1_harmonised_algorithm_study.csv',index=False)
pd.DataFrame(contrasts).to_csv(OUT/'r1_harmonised_paired_algorithm_change.csv',index=False)
print(summary[(summary.source=='full')&(summary.window=='study')][['K','n','lr_sens','cusum_sens','sensitivity_gap','sensitivity_gap_mcse','lr_burden_py','cusum_burden_py','burden_gap','burden_gap_mcse']].to_string(index=False))
print(summary[(summary.source=='harmonised')&(summary.window=='study')][['K','n','strategy','lr_sens','cusum_sens','sensitivity_gap','sensitivity_gap_mcse','lr_burden_py','cusum_burden_py','burden_gap','burden_gap_mcse']].to_string(index=False))
print(pd.DataFrame(contrasts).query("window=='study'").to_string(index=False))
