"""Step 4. True AUROC differences at K = 20-160, prevalence 10% (60 replicates per K, about 80 s).
Run from the repository root:  python 4_true_differences.py OUT 600
"""
import os,sys,time
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
sys.dont_write_bytecode=True; sys.path.insert(0,'src')
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from restest import config as C, metrics as M
from restest.data import dev_cohort, make_bundle, test_bundle
from restest.methods import get
from restest.models import patient_folds
from restest.evaluation import cv_oof
CACHE=Path('results/full/cache'); NM=('calendar','lr','hybrid')
def job(a):
    n,k,rep,B=a; cfg=C.scenario_config([s for s in C.load_grid() if s['name']=='core_K20'][0]); test=test_bundle(cfg,CACHE)
    cfg=C.deep_merge(cfg,{'cohort':{'n_patients':n,'n_events':k}}); cfg['analysis']['horizons']=[30]
    rng=np.random.default_rng([rep,n,99]); dev=make_bundle(dev_cohort(cfg,rep+50000),cfg,[30]); inst=dev.lm[30]; ti=test.lm[30]
    r={'N':n,'K':k,'rep':rep}; oof={}; fp=patient_folds(np.arange(n),dev.cohort.event,5,rng)
    for m in NM:
        g=get(m); st=g.fit(dev,30,np.arange(len(inst)),np.ones(n,bool),rng); r['ref_'+m]=M.auroc(ti.label,g.predict_lm(st,test,30),ti.weight)
        r['ap_'+m]=M.auprc(ti.label,g.predict_lm(st,test,30),ti.weight)
        if B: oof[m]=cv_oof(g,dev,30,fp,rng)[0]
    if B:
        o=np.argsort(inst.pat,kind='stable'); d={'hyb_lr':[], 'lr_cal':[]}
        for _ in range(B//50):
            W=M.patient_bootstrap_weights(inst.pat,50,rng); v={m:M.auroc_matrix(inst.label,oof[m],W) for m in NM}
            d['hyb_lr']+=list(v['hybrid']-v['lr']); d['lr_cal']+=list(v['lr']-v['calendar'])
        for p,(x,y) in {'hyb_lr':('hybrid','lr'),'lr_cal':('lr','calendar')}.items():
            lo,hi=np.quantile(d[p],[.025,.975]); ref=r['ref_'+x]-r['ref_'+y]
            r[p+'_est']=M.auroc(inst.label,oof[x])-M.auroc(inst.label,oof[y]); r[p+'_dec']=lo>0 or hi<0; r[p+'_ok']=(lo>0 and ref>0) or (hi<0 and ref<0); r[p+'_w']=hi-lo
    return r
if __name__=='__main__':
    t=time.time(); lim=float(sys.argv[2]); jobs=[(n,k,rep,0) for rep in range(101,101+int(os.environ.get('REPS','60'))) for n,k in ((1600,160),(200,20),(800,80),(400,40))]; out=[]
    ex=ProcessPoolExecutor(10); fs=[ex.submit(job,j) for j in jobs]
    try:
        for f in as_completed(fs,timeout=lim): out.append(f.result())
    except Exception as e: print('stopped:',type(e).__name__)
    pd.DataFrame(out).to_parquet(sys.argv[1]+'/simB0.parquet'); print(len(out),'of',len(jobs),round(time.time()-t),'s',flush=True)
    ex.shutdown(wait=True,cancel_futures=True)
    d=pd.DataFrame(out); d['hybrid_minus_lr']=d.ref_hybrid-d.ref_lr; d['lr_minus_calendar']=d.ref_lr-d.ref_calendar
    print(d.groupby('K').size().to_dict()); print(d.groupby('K')[['hybrid_minus_lr','lr_minus_calendar']].agg(['mean','sem']).round(4).to_string())
