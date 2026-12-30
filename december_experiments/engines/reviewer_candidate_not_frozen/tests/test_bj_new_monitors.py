import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from conftest import toy_cohort,replace_draws
from bj_new_monitors import scores
import numpy as np

def test_scores_finite_after_baseline_and_future_invariant():
 c=toy_cohort([[(30,0),(40,.01),(50,.02),(60,.3),(70,.4),(80,.2)],[(30,0),(40,0),(50,0),(60,.1),(70,.1),(80,.2)]])
 p=replace_draws(c,c.d_pat,c.d_day,c.d_logcr+np.where(c.d_day>=80,.7,0));a,b=scores(c,.07),scores(p,.07)
 for n in a:
  assert np.isnan(a[n][c.d_pos<3]).all();assert np.isfinite(a[n][c.d_pos>=3]).all();np.testing.assert_allclose(a[n][c.d_day<80],b[n][c.d_day<80],equal_nan=True,rtol=0,atol=1e-12)
