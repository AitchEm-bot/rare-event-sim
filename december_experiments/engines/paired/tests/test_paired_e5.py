import numpy as np
from restest.paired_e5 import (patient_counts,paired_auc,paired_sensitivity,pair_record,partitions,run_e5)
from restest.data import make_bundle, dev_cohort, test_cohort as make_test_cohort

def test_paired_auc_identity_and_reversal():
    y=np.array([0,1,0,1,0,1]);p=np.repeat(np.arange(3),2)
    a=np.array([.1,.5,.3,.7,.2,.6]);b=np.array([.4,.1,.2,.9,.6,.5])
    W=patient_counts(3,300,np.random.default_rng(2))
    np.testing.assert_array_equal(W.sum(axis=1),300*[3])
    assert paired_auc(y,a,a,p,W)==(0.,0.,0.,300)
    x=paired_auc(y,a,b,p,W);z=paired_auc(y,b,a,p,W)
    np.testing.assert_allclose(x[:3],[-z[0],-z[2],-z[1]])
    assert x[3]==z[3]

def test_missing_cases_abstain():
    W=patient_counts(4,30,np.random.default_rng(0))
    a=np.array([False,False,True,True]);b=~a
    x=paired_sensitivity(np.zeros(4,bool),a,b,W)
    assert np.isnan(x[:3]).all() and x[3]==0
    r=pair_record(*x,.1,np.nan)
    assert not r["interval_defined"] and not r["pick_complex"] and r["regret"]==.1
    auc=paired_auc(np.zeros(4),a,b,np.arange(4),W)
    assert np.isnan(auc[:3]).all() and auc[3]==0

def test_sensitivity_and_ci_reverse():
    W=patient_counts(5,500,np.random.default_rng(3))
    ev=np.array([1,1,0,0,1],bool);a=np.array([1,1,0,0,0],bool);b=np.array([0,0,0,0,1],bool)
    x=paired_sensitivity(ev,a,b,W);z=paired_sensitivity(ev,b,a,W)
    np.testing.assert_allclose(x[:3],[-z[0],-z[2],-z[1]])
    assert x[3]==z[3]
    same=paired_sensitivity(ev,a,a,W);assert same[:3]==(0.,0.,0.)

def test_shared_partitions_and_smoke(smoke_cfg):
    cfg=smoke_cfg
    dev=make_bundle(dev_cohort(cfg,1),cfg);test=make_bundle(make_test_cohort(cfg),cfg)
    folds,split=partitions(cfg,1,dev)
    assert set(folds)==set(range(5)) and split.any() and not split.all()
    assert all((dev.cohort.event & (folds==i)).sum()==1 for i in range(5))
    d=run_e5(cfg,1,test)
    assert len(d)==16 and not d.duplicated(["pair","strategy","rule","window"]).any()
    assert (d.n_defined<=cfg["validation"]["ci_bootstrap_B"]).all()
    assert (d.regret>=0).all() and (d.point_regret>=0).all()
    d2=run_e5(cfg,1,test)
    import pandas as pd
    pd.testing.assert_frame_equal(d,d2)

def test_detector_future_measurements(smoke_cfg):
    from restest.detectors import Detector
    from conftest import replace_draws
    cfg=smoke_cfg; dev=make_bundle(dev_cohort(cfg,1),cfg)
    test=make_test_cohort(cfg); detector=Detector("lr","d14",True)
    st=detector.fit(dev,np.ones(dev.cohort.n,bool),np.random.default_rng(9))
    before=test.d_day<180
    pert=replace_draws(test,test.d_pat,test.d_day,test.d_logcr+np.where(before,0.,.7))
    a=detector.check_scores(st,make_bundle(test,cfg))
    b=detector.check_scores(st,make_bundle(pert,cfg))
    np.testing.assert_allclose(a[before],b[before],rtol=0,atol=1e-12)
