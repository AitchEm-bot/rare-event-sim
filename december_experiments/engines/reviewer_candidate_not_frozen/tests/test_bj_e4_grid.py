import numpy as np
from conftest import cfg_with
from restest.data import dev_cohort,make_bundle
from restest.features import landmark_grid,build_landmarks

def test_common_grid_and_labels():
 cfg=cfg_with({'analysis':{'landmark_end':305}},horizons=(14,30,60));c=dev_cohort(cfg,1);b=make_bundle(c,cfg)
 assert np.array_equal(landmark_grid(cfg,14),landmark_grid(cfg,60));assert landmark_grid(cfg,60)[-1]==301
 for h in (14,30,60):
  assert np.array_equal(b.lm[h].pat,b.lm[60].pat) and np.array_equal(b.lm[h].t,b.lm[60].t)
  assert np.array_equal(b.lm[h].label,build_landmarks(c,cfg,h).label)
  assert np.all(b.lm[h].t+h<=365)
 assert np.all(b.lm[14].label<=b.lm[30].label) and np.all(b.lm[30].label<=b.lm[60].label)

def test_default_grid_preserved():
 cfg=cfg_with({},horizons=(14,30,60));assert landmark_grid(cfg,14)[-1]==350 and landmark_grid(cfg,60)[-1]==301
