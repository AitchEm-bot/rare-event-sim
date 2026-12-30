import pandas as pd
from restest.e5_full import run_full
from restest.paired_e5 import run_e5
from restest.data import make_bundle,test_cohort as make_test_cohort

def test_full_composition(smoke_cfg):
    cfg=smoke_cfg; test=make_bundle(make_test_cohort(cfg),cfg)
    old=run_e5(cfg,1,test)
    full=run_full(cfg,1,test)
    assert len(full)==28
    keys=["pair","strategy","rule","window"]
    primary=full.query("protocol in ['landmark','oof']")[old.columns]
    pd.testing.assert_frame_equal(old.sort_values(keys).reset_index(drop=True),primary.sort_values(keys).reset_index(drop=True))
