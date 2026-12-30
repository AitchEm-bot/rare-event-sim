"""Trace one pilot replicate; no changes to calibration or estimates."""
from pathlib import Path
import sys
import json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]/"digital_twin_kidney-main"
sys.path.insert(0,str(ROOT/"src"))
from restest import paired_e5 as E, config as C
from restest.data import test_bundle
cfg=C.scenario_config({**next(s for s in C.load_grid() if s["name"]=="core_K5"),"horizons":[30]})
old=E.detector_threshold
old_score=E.Detector.check_scores
notes=[]
def threshold(dev,score,cfg,mask,mode):
    th=old(dev,score,cfg,mask,mode)
    z=score[np.isfinite(score)&mask[dev.cohort.d_pat]]
    notes.append({"mode":mode,"n_training_patients":int(mask.sum()),"threshold":float(th),
                  "cal_score_quantiles":np.quantile(z,[0,.5,.9,.99,1]).tolist()})
    return th
def scores(self,state,b):
    s=old_score(self,state,b)
    if b.cohort.n>200:
        z=s[np.isfinite(s)]
        notes.append({"test_score_quantiles":np.quantile(z,[0,.5,.9,.99,1]).tolist()})
    return s
E.detector_threshold=threshold
E.Detector.check_scores=scores
test=test_bundle(cfg,Path(__file__).parent/"e5_pilot"/"cache")
df=E.run_e5(cfg,1,test)
print(json.dumps(notes,indent=2))
print(df.query("pair=='lr_d14-cusum' and rule=='run' and window=='study'")[["strategy","internal_burden_a","test_burden_a","split_test_burden_a"]].to_string(index=False))
