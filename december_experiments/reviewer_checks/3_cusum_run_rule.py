"""Step 3. Reset vs non-reset CUSUM, both with run-grouped episodes (150 replicates per K, about 15 s).
Run from the repository root:  python 3_cusum_run_rule.py
"""
import os,sys,time
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
sys.dont_write_bytecode=True; sys.path.insert(0,'src')
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from restest import config as C, cusum as cs, monitoring as MON
from restest.data import dev_cohort, make_bundle, test_bundle
from restest.methods import get
CACHE=Path('results/full/cache')
def cal(dev,st,mode,cfg):
    lo,hi=0.,60.
    for _ in range(30):
        m=.5*(lo+hi)
        if MON.burden_rate(dev.cohort, cs.run(dev.cohort,st['sigma'],st['k'],m,st['nb']).alarm, mode, cfg)<=.5: hi=m
        else: lo=m
    return hi
def job(a):
    k,reps=a; cfg=C.scenario_config([s for s in C.load_grid() if s['name']==f'core_K{k}'][0]); test=test_bundle(cfg,CACHE); out=[]; m=get('cusum')
    for rep in reps:
        dev=make_bundle(dev_cohort(cfg,rep),cfg,[30]); st=m.fit(dev,30,None,np.ones(dev.cohort.n,bool),np.random.default_rng(rep))
        for lab in ('reset','nonreset'):
            if lab=='reset':
                al=cs.run(test.cohort,st['sigma'],st['k'],cal(dev,st,'run',cfg),st['nb']).alarm
            else:
                thr=MON.calibrate_threshold(dev.cohort,m.check_scores(st,dev),.5,cfg,mode='run'); s=m.check_scores(st,test); al=np.where(np.isfinite(s),s>thr,False)
            stt=MON.episode_starts(test.cohort,al,'run'); e=MON.evaluate(test.cohort,al,stt,'study',cfg); p=MON.evaluate(test.cohort,al,stt,'true',cfg)
            out.append((k,rep,lab,e['sens'],p['sens'],e['burden_py']))
    return out
if __name__=='__main__':
    t=time.time(); R=150
    jobs=[(k,list(range(1+i,R+1,3))) for k in (5,10,20,40) for i in range(3)]
    with ProcessPoolExecutor(10) as ex: d=pd.DataFrame(sum(ex.map(job,jobs),[]),columns='K rep cusum study prodrome burden'.split())
    print(d.groupby(['K','cusum'])[['study','prodrome','burden']].agg(['mean','sem']).round(4).to_string(),round(time.time()-t),'s')
