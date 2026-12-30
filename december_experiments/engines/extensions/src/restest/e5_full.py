"""E5 full-run composition; unchanged AUROC calculation + both frozen calibration protocols."""
import numpy as np
import pandas as pd
from .paired_e5 import (make_bundle,dev_cohort,H,partitions,patient_counts,rng_for,METHODS,get,fit_lm,auc_test,PAIRS,paired_auc,pair_record)
from .e5_calibration import run_calibration

def run_auc(cfg,rep,test):
    dev=make_bundle(dev_cohort(cfg,rep),cfg); inst=dev.lm[H]
    n=dev.cohort.n; allpat=np.ones(n,bool); folds,split=partitions(cfg,rep,dev)
    B=int(cfg["validation"]["ci_bootstrap_B"])
    cv_counts=patient_counts(n,B,rng_for(cfg,rep,"bootstrap-cv"))
    sp_counts=patient_counts(int(split.sum()),B,rng_for(cfg,rep,"bootstrap-split"))
    cv={}; sp={}; truth={}; truth_split={}
    sp_rows=np.flatnonzero(split[inst.pat]); pos=np.flatnonzero(split)
    for name in METHODS:
        m=get(name)
        full=fit_lm(name,dev,allpat,cfg,rep,"full")
        truth[name]=auc_test(full,m,test)
        ss=fit_lm(name,dev,~split,cfg,rep,"split")
        sp[name]=m.predict_lm(ss,dev,H,sp_rows); truth_split[name]=auc_test(ss,m,test)
        oof=np.full(len(inst),np.nan)
        for f in np.unique(folds):
            mask=folds==f; rows=np.flatnonzero(mask[inst.pat]); state=fit_lm(name,dev,~mask,cfg,rep,f"outer{f}")
            oof[rows]=m.predict_lm(state,dev,H,rows)
        assert np.isfinite(oof).all()
        cv[name]=oof
    recs=[]
    for a,b in PAIRS:
        for strategy,rows,scores,pat,count,ref_split in (
            ("cv",np.arange(len(inst)),cv,inst.pat,cv_counts,np.nan),
            ("split",sp_rows,sp,np.searchsorted(pos,inst.pat[sp_rows]),sp_counts,truth_split[a]-truth_split[b])):
            ci=paired_auc(inst.label[rows],scores[a],scores[b],pat,count)
            recs.append(pair_record(*ci,truth[a]-truth[b],ref_split,pair=a+"-"+b,
                strategy=strategy,rule="na",window="landmark",metric="auroc",
                n_eval_events=int(dev.cohort.event.sum() if strategy=="cv" else dev.cohort.event[split].sum())))
    test.extra.pop("cusum_cache",None)
    df=pd.DataFrame(recs);df.insert(0,"rep",rep);df.insert(0,"scenario",cfg["scenario"]["name"]);df["protocol"]="landmark"
    return df

def run_full(cfg,rep,test):
    return pd.concat([run_auc(cfg,rep,test),run_calibration(cfg,rep,test)],ignore_index=True)
