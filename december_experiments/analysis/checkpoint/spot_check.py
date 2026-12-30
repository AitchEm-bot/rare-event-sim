"""Replay five original, deterministically sampled replicates (no new analysis scenarios)."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[key]='1'
import sys, random, json, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
ROOT=Path(sys.argv[1]).resolve()
OUT=Path(sys.argv[2]).resolve()
sys.path.insert(0,str(ROOT/'src'))
from restest.config import load_grid, scenario_config
from restest.data import test_bundle
from restest.runner import run_replicate,write_atomic
KEYS=['scenario','rep','horizon','method','strategy','metric']
VALS=['value','true','true_alt','ci_lo','ci_hi']
def execute(job):
    sc,reps=job
    cfg=scenario_config({s['name']:s for s in load_grid()}[sc])
    start=time.monotonic()
    bundle=test_bundle(cfg,None)
    print(sc,'reference cohort regenerated',round(time.monotonic()-start,2),flush=True)
    rows=[]
    for rep in reps:
        t=time.monotonic()
        new=run_replicate(cfg,rep,bundle)
        write_atomic(new,OUT/'replayed'/sc/f'rep_{rep:04d}.parquet')
        old=pd.read_parquet(ROOT/'results/full/raw'/sc/f'rep_{rep:04d}.parquet')
        old=old[old.strategy!='_timing'];new=new[new.strategy!='_timing']
        p=old.merge(new,on=KEYS,how='left',suffixes=('_old','_new'),indicator=True,validate='one_to_one')
        row={'scenario':sc,'rep':rep,'elapsed_seconds':round(time.monotonic()-t,3),'original_rows':len(old),'new_rows':len(new),'missing':int((p._merge!='both').sum())}
        for c in VALS:
            a=p[c+'_old'].to_numpy(); b=p[c+'_new'].to_numpy()
            exact=(a==b)|(np.isnan(a)&np.isnan(b))
            close=np.isclose(a,b,rtol=1e-10,atol=1e-12,equal_nan=True)
            row['exact_diff_'+c]=int((~exact).sum());row['tolerance_diff_'+c]=int((~close).sum())
            if (~close).any():p.loc[~close,KEYS+[c+'_old',c+'_new']].to_csv(OUT/f'differences_{sc}_{rep}_{c}.csv',index=False)
        rows.append(row)
        print(json.dumps(row),flush=True)
        pd.DataFrame(rows).to_csv(OUT/f'spot_{sc}.csv',index=False)
    return rows
if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    paths=sorted((ROOT/'results/full/raw').glob('*/rep_*.parquet'))
    selected=random.Random(20261222).sample(paths,5)
    jobs={}
    for p in selected: jobs.setdefault(p.parent.name,[]).append(int(p.stem.split('_')[1]))
    print('Random seed 20261222, selection', jobs,flush=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        result=[x for batch in pool.map(execute,jobs.items()) for x in batch]
    pd.DataFrame(result).to_csv(OUT/'spot_check.csv',index=False)
