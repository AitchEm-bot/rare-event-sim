import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
from bj_validation_pilot import plus632
def test_plus632():
 assert np.allclose(plus632(.8,.8),(.8,0,.632))
 v,r,w=plus632(.9,.5);assert np.allclose([v,r,w],[.5,1,1])
 v,r,w=plus632(.8,.6);assert .6<v<.8 and 0<r<1 and .632<w<1
 assert np.isnan(plus632(.9,np.nan)[0])
