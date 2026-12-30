"""E5 alarm-calibration sensitivity pilot, no modification of original E5."""
from __future__ import annotations
import numpy as np
import pandas as pd
from . import monitoring as MON
from . import paired_e5 as E
from .data import dev_cohort, make_bundle
from .detectors import Detector
from .models import patient_folds

def threshold(dev, scores, cfg, mask, mode):
    return E.detector_threshold(dev, scores, cfg, mask, mode)

def evaluate(b, alarms, kind, mode, cfg, mask=None):
    return MON.evaluate(b.cohort, alarms, MON.episode_starts(b.cohort,alarms,mode),kind,cfg,mask)

def run_calibration(cfg, rep, test):
    dev=make_bundle(dev_cohort(cfg,rep),cfg); c=dev.cohort; n=c.n
    allpat=np.ones(n,bool); folds,split=E.partitions(cfg,rep,dev); tr=~split
    det=Detector("lr","d14",True)
    nd=len(c.d_pat); oof=np.full(nd,np.nan)
    modes=sorted({r[0] for r in E.RULES.values()})
    fold_alarms={mode:np.zeros(nd,bool) for mode in modes}
    fold_thresholds={mode:[] for mode in modes}
    cv_c={rule:np.zeros(nd,bool) for rule in E.RULES}
    full_d=E.detector_fit(det,dev,allpat,cfg,rep,"full")
    full_c=E.cusum_limits(dev,allpat,cfg)
    for f in np.unique(folds):
        te=folds==f; train=~te; draw=te[c.d_pat]
        st=E.detector_fit(det,dev,train,cfg,rep,f"outer{f}")
        scores=det.check_scores(st,dev)
        oof[draw]=scores[draw]
        state=E.cusum_limits(dev,train,cfg)
        for mode in modes:
            th=threshold(dev,scores,cfg,train,mode)
            fold_thresholds[mode].append(th)
            fold_alarms[mode][draw]=E.alarm(scores,th)[draw]
        for rule,(_,cm) in E.RULES.items():
            cv_c[rule][draw]=E.cusum_alarm(state,dev,cm)[draw]
    # Same split training fits and inner OOF scores as original E5.
    upat=np.flatnonzero(tr)
    inner=patient_folds(upat,c.event[upat],int(cfg["validation"]["inner_folds"]),E.rng_for(cfg,rep,"split-calibration"))
    sp_oof=np.full(nd,np.nan)
    for f in np.unique(inner):
        va=np.zeros(n,bool); va[upat[inner==f]]=True
        st=E.detector_fit(det,dev,tr&~va,cfg,rep,f"split-calibration{f}")
        draw=va[c.d_pat]; sp_oof[draw]=det.check_scores(st,dev)[draw]
    sp_d=E.detector_fit(det,dev,tr,cfg,rep,"split-full")
    sp_c=E.cusum_limits(dev,tr,cfg)
    fd=det.check_scores(full_d,dev); sd=det.check_scores(sp_d,dev)
    ft=det.check_scores(full_d,test); st=det.check_scores(sp_d,test)
    B=int(cfg["validation"]["ci_bootstrap_B"])
    cv_counts=E.patient_counts(n,B,E.rng_for(cfg,rep,"bootstrap-cv"))
    sp_counts=E.patient_counts(int(split.sum()),B,E.rng_for(cfg,rep,"bootstrap-split"))
    records=[]
    for rule,(dm,cm) in E.RULES.items():
        cf=E.cusum_alarm(full_c,test,cm)
        cs=E.cusum_alarm(sp_c,test,cm)
        cv= cv_c[rule]
        csp=E.cusum_alarm(sp_c,dev,cm)
        for protocol in ("oof","fitted"):
            tf=threshold(dev,oof if protocol=="oof" else fd,cfg,allpat,dm)
            ts=threshold(dev,sp_oof if protocol=="oof" else sd,cfg,tr,dm)
            af=E.alarm(ft,tf); ass=E.alarm(st,ts)
            acv=E.alarm(oof,tf) if protocol=="oof" else fold_alarms[dm]
            asp=E.alarm(sd,ts)
            for kind in ("study","true"):
                fa=evaluate(test,af,kind,dm,cfg); fb=evaluate(test,cf,kind,cm,cfg)
                sa=evaluate(test,ass,kind,dm,cfg); sb=evaluate(test,cs,kind,cm,cfg)
                for strat,mask,a,b,counts,refalt,th,tmin,tmax in (
                    ("cv",allpat,acv,cv,cv_counts,np.nan,tf,
                     min(fold_thresholds[dm]) if protocol=="fitted" else tf,
                     max(fold_thresholds[dm]) if protocol=="fitted" else tf),
                    ("split",split,asp,csp,sp_counts,sa["sens"]-sb["sens"],ts,ts,ts)):
                    da=E.detected(c,a,kind,cfg); db=E.detected(c,b,kind,cfg)
                    ci=E.paired_sensitivity(c.event[mask],da[mask],db[mask],counts)
                    ea=evaluate(dev,a,kind,dm,cfg,mask); eb=evaluate(dev,b,kind,cm,cfg,mask)
                    assert np.isclose(ci[0],ea["sens"]-eb["sens"],equal_nan=True)
                    records.append(E.pair_record(*ci,fa["sens"]-fb["sens"],refalt,
                       pair="lr_d14-cusum",strategy=strat,rule=rule,window=kind,metric="sensitivity",protocol=protocol,
                       internal_burden_a=ea["burden_py"],internal_burden_b=eb["burden_py"],
                       test_burden_a=fa["burden_py"],test_burden_b=fb["burden_py"],
                       split_test_burden_a=sa["burden_py"],split_test_burden_b=sb["burden_py"],
                       independent_detector_sensitivity=fa["sens"],independent_cusum_sensitivity=fb["sens"],
                       split_detector_sensitivity=sa["sens"],split_cusum_sensitivity=sb["sens"],
                       calibration_burden_a=MON.burden_rate(c,E.alarm(oof if protocol=="oof" else fd,tf),dm,cfg,allpat),
                       split_calibration_burden_a=MON.burden_rate(c,E.alarm(sp_oof if protocol=="oof" else sd,ts),dm,cfg,tr),
                       threshold=th,cv_threshold_min=tmin,cv_threshold_max=tmax,n_eval_events=int(c.event[mask].sum())))
    test.extra.pop("cusum_cache",None)
    d=pd.DataFrame(records);d.insert(0,"rep",rep);d.insert(0,"scenario",cfg["scenario"]["name"])
    return d
