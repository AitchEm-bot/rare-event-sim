"""Post hoc E5: paired fixed-prediction patient bootstrap, isolated from published runner."""
from __future__ import annotations
import numpy as np
import pandas as pd
from . import metrics as M, monitoring as MON, cusum as CS
from .config import stable_key
from .data import dev_cohort, make_bundle
from .methods import get
from .detectors import Detector
from .models import patient_folds, stratified_split

BRANCH = 505
METHODS = ("calendar", "lr", "hybrid")
RULES = {"run": ("run", "run"), "native": ("run", "each"), "refr30": ("refractory30", "refractory30")}
PAIRS = (("lr","calendar"), ("hybrid","lr"))
H = 30

def rng_for(cfg, rep, key):
    return np.random.default_rng(np.random.SeedSequence(int(cfg["seed"]), spawn_key=(int(rep), BRANCH, stable_key(key))))

def patient_counts(n, B, rng):
    return rng.multinomial(n, np.full(n, 1/n), size=B) if n else np.zeros((B,0), int)

def interval(draws):
    z = np.asarray(draws); z = z[np.isfinite(z)]
    if len(z) < .5 * len(draws) or not len(z):
        return np.nan, np.nan, len(z)
    return *np.quantile(z, [.025,.975]), len(z)

def paired_auc(y, a, b, row_patient, counts):
    if len(y) == 0: return np.nan, np.nan, np.nan, 0
    point = M.auroc(y,a) - M.auroc(y,b)
    vals = []
    for start in range(0,len(counts),100):
        W = counts[start:start+100, row_patient].astype(np.float32)
        vals.extend(M.auroc_matrix(y,a,W) - M.auroc_matrix(y,b,W))
    return point, *interval(vals)

def paired_sensitivity(event, a, b, counts):
    d = a.astype(float)-b.astype(float)
    event = np.asarray(event,bool)
    den = counts[:,event].sum(axis=1)
    num = counts[:,event] @ d[event]
    with np.errstate(divide="ignore",invalid="ignore"):
        vals = np.where(den>0,num/den,np.nan)
    point = d[event].mean() if event.any() else np.nan
    return point, *interval(vals)

def detected(cohort, alarms, kind, cfg):
    ws,we = MON.window_bounds(cohort,kind,cfg)
    dp,dd=cohort.d_pat,cohort.d_day
    hit=alarms & cohort.event[dp] & (dd>=ws[dp]) & (dd<=we[dp])
    return np.bincount(dp[hit],minlength=cohort.n)>0

def pair_record(point, lo, hi, n_defined, reference, ref_split, **kw):
    good=bool(np.isfinite([lo,hi]).all())
    call=1 if good and lo>0 else (-1 if good and hi<0 else 0)
    selected=call==1
    plain=bool(np.isfinite(point) and point>0)
    def regret(select):
        return max(0.,reference)-(reference if select else 0.) if np.isfinite(reference) else np.nan
    return dict(estimate=point, ci_lo=lo, ci_hi=hi, n_defined=n_defined, reference=reference,
        reference_split=ref_split, interval_defined=good, call=call, pick_complex=selected,
        point_pick_complex=plain, regret=regret(selected), point_regret=regret(plain), **kw)

def auc_test(state, model, test):
    t=test.lm[H]
    return M.auroc(t.label,model.predict_lm(state,test,H),t.weight)

def partitions(cfg, rep, dev):
    upat=np.arange(dev.cohort.n)
    folds=patient_folds(upat,dev.cohort.event,int(cfg["validation"]["outer_folds"]),rng_for(cfg,rep,"outer"))
    split=stratified_split(upat,dev.cohort.event,float(cfg["validation"]["split_test_fraction"]),rng_for(cfg,rep,"split"))
    return folds,split

def fit_lm(name,dev,mask,cfg,rep,key):
    m=get(name); rows=np.flatnonzero(mask[dev.lm[H].pat])
    return m.fit(dev,H,rows,mask,rng_for(cfg,rep,"fit:"+name+":"+key))

def detector_fit(det,dev,mask,cfg,rep,key):
    return det.fit(dev,mask,rng_for(cfg,rep,"fit:detector:"+key))

def alarm(score,th):
    return np.isfinite(score)&(score>th)

def cusum_limits(dev, mask, cfg):
    c=dev.cohort
    a=cfg["analysis"]; sigma=CS.sigma_hat(c,mask); k=float(a["cusum_k"]); nb=int(a["baseline_draws"])
    target=float(a["fa_target_per_year"])
    h={}
    for mode in {x[1] for x in RULES.values()}:
        if mode=="each":
            lim=CS.calibrate_h(c,sigma,k,target,mask,nb)
        else:
            # Same bisection convention as review_run, with training mask enforced.
            lo,hi=0.,60.
            def rate(x):
                return MON.burden_rate(c,CS.run(c,sigma,k,x,nb).alarm,mode,cfg,mask)
            for _ in range(40):
                mid=(lo+hi)/2
                if rate(mid)<=target: hi=mid
                else: lo=mid
            lim=hi
            if rate(lim)>target+1e-12: raise ValueError("CUSUM calibration exceeds target")
        h[mode]=lim
    return sigma,k,nb,h

def cusum_alarm(state,b,mode):
    sigma,k,nb,h=state
    return CS.run(b.cohort,sigma,k,h[mode],nb).alarm

def detector_threshold(dev,score,cfg,mask,mode):
    return MON.calibrate_threshold(dev.cohort,score,float(cfg["analysis"]["fa_target_per_year"]),cfg,mask,mode=mode)

def monitor_eval(dev,test,cfg,rep,folds,split,counts_cv,counts_sp):
    c=dev.cohort; n=c.n; allpat=np.ones(n,bool); det=Detector("lr","d14",True)
    nd=len(c.d_pat)
    oof=np.full(nd,np.nan); seen=np.zeros(nd,bool)
    cs_cv={mode:np.zeros(nd,bool) for mode in RULES}
    full_d=detector_fit(det,dev,allpat,cfg,rep,"full")
    full_c=cusum_limits(dev,allpat,cfg)
    for f in np.unique(folds):
        te=folds==f; tr=~te; draw=te[c.d_pat]
        st=detector_fit(det,dev,tr,cfg,rep,f"outer{f}")
        oof[draw]=det.check_scores(st,dev)[draw]; seen[draw]=True
        state=cusum_limits(dev,tr,cfg)
        for rule,(_,mode) in RULES.items(): cs_cv[rule][draw]=cusum_alarm(state,dev,mode)[draw]
    assert seen.all()
    # Separate training-only cross-fitting for split threshold calibration.
    tr=~split; upat=np.flatnonzero(tr)
    inner=patient_folds(upat,c.event[upat],int(cfg["validation"]["inner_folds"]),rng_for(cfg,rep,"split-calibration"))
    sp_oof=np.full(nd,np.nan)
    for f in np.unique(inner):
        va=np.zeros(n,bool);va[upat[inner==f]]=True
        st=detector_fit(det,dev,tr&~va,cfg,rep,f"split-calibration{f}")
        draw=va[c.d_pat]; sp_oof[draw]=det.check_scores(st,dev)[draw]
    sp_d=detector_fit(det,dev,tr,cfg,rep,"split-full")
    sp_c=cusum_limits(dev,tr,cfg)
    score_sp=det.check_scores(sp_d,dev); score_fulltest=det.check_scores(full_d,test); score_sptest=det.check_scores(sp_d,test)
    rows=[]
    for rule,(dm,cm) in RULES.items():
        th_cv=detector_threshold(dev,oof,cfg,allpat,dm)
        th_sp=detector_threshold(dev,sp_oof,cfg,tr,dm)
        al_cv=alarm(oof,th_cv); al_sp=alarm(score_sp,th_sp)
        al_ft=alarm(score_fulltest,th_cv); al_st=alarm(score_sptest,th_sp)
        cus_ft=cusum_alarm(full_c,test,cm); cus_st=cusum_alarm(sp_c,test,cm)
        cus_sp=cusum_alarm(sp_c,dev,cm)
        for kind in ("study","true"):
            refa=MON.evaluate(test.cohort,al_ft,MON.episode_starts(test.cohort,al_ft,dm),kind,cfg)
            refb=MON.evaluate(test.cohort,cus_ft,MON.episode_starts(test.cohort,cus_ft,cm),kind,cfg)
            sa=MON.evaluate(test.cohort,al_st,MON.episode_starts(test.cohort,al_st,dm),kind,cfg)
            sb=MON.evaluate(test.cohort,cus_st,MON.episode_starts(test.cohort,cus_st,cm),kind,cfg)
            for strategy, mask, da, ca, counts, rsplit in (
                ("cv",allpat,al_cv,cs_cv[rule],counts_cv,np.nan),
                ("split",split,al_sp,cus_sp,counts_sp,sa["sens"]-sb["sens"])):
                a=detected(c,da,kind,cfg); b=detected(c,ca,kind,cfg)
                ci=paired_sensitivity(c.event[mask],a[mask],b[mask],counts)
                ea=MON.evaluate(c,da,MON.episode_starts(c,da,dm),kind,cfg,mask)
                eb=MON.evaluate(c,ca,MON.episode_starts(c,ca,cm),kind,cfg,mask)
                assert np.isclose(ci[0],ea["sens"]-eb["sens"],equal_nan=True)
                rows.append(pair_record(*ci,refa["sens"]-refb["sens"],rsplit,
                    pair="lr_d14-cusum",strategy=strategy,rule=rule,window=kind,metric="sensitivity",
                    internal_burden_a=ea["burden_py"],internal_burden_b=eb["burden_py"],
                    test_burden_a=refa["burden_py"],test_burden_b=refb["burden_py"],
                    split_test_burden_a=sa["burden_py"],split_test_burden_b=sb["burden_py"],
                    n_eval_events=int(c.event[mask].sum())))
    return rows

def run_e5(cfg,rep,test):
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
    recs+=monitor_eval(dev,test,cfg,rep,folds,split,cv_counts,sp_counts)
    test.extra.pop("cusum_cache",None)
    df=pd.DataFrame(recs);df.insert(0,"rep",rep);df.insert(0,"scenario",cfg["scenario"]["name"])
    return df
