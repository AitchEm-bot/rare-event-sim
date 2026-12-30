import numpy as np
import pandas as pd
from restest import paired_e5 as E
from restest.e5_calibration import run_calibration,threshold
from restest.data import make_bundle,dev_cohort,test_cohort as make_test_cohort
from restest.detectors import Detector

def test_calibration_train_mask(smoke_cfg):
    cfg=smoke_cfg; b=make_bundle(dev_cohort(cfg,1),cfg)
    _,split=E.partitions(cfg,1,b)
    det=Detector("lr","d14",True)
    st=E.detector_fit(det,b,~split,cfg,1,"split-full")
    s=det.check_scores(st,b); th=threshold(b,s,cfg,~split,"run")
    changed=s.copy();changed[split[b.cohort.d_pat]]=100.
    assert threshold(b,changed,cfg,~split,"run")==th

def test_calibration_oof_replay(smoke_cfg):
    cfg=smoke_cfg; test=make_bundle(make_test_cohort(cfg),cfg)
    orig=E.run_e5(cfg,1,test).query("metric=='sensitivity'").reset_index(drop=True)
    result=run_calibration(cfg,1,test)
    assert len(result)==24
    keys=["scenario","rep","pair","strategy","rule","window"]
    baseline=result.query("protocol=='oof'").loc[:,orig.columns]
    pd.testing.assert_frame_equal(orig.sort_values(keys).reset_index(drop=True),baseline.sort_values(keys).reset_index(drop=True))
    assert (result.calibration_burden_a<=.5+1e-12).all()
    assert (result.split_calibration_burden_a<=.5+1e-12).all()
    for field in ["test_burden_b","split_test_burden_b"]:
        p=result.pivot(index=keys,columns="protocol",values=field)
        np.testing.assert_array_equal(p.oof,p.fitted)
