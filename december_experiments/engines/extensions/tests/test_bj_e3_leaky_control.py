"""Deliberately noncausal score should FAIL the future-draw perturbation gate."""
import numpy as np
import pytest
from conftest import toy_cohort, replace_draws

def leaky_score(c,pat,t):
 # Intentionally interpolates between preceding AND future measurement.
 return np.array([np.interp(day,c.d_day[c.d_pat==p],c.d_logcr[c.d_pat==p]) for p,day in zip(pat,t)])

def test_leakage_gate_fails_future_interpolation():
 c=toy_cohort([[(40,0.),(60,0.1),(80,.3)],[(40,0.),(60,0.),(80,.1)]])
 pat=np.array([0,1]);t=np.array([70,70]);changed=replace_draws(c,c.d_pat,c.d_day,c.d_logcr+np.where(c.d_day>=80,.7,0.))
 v0,v1=leaky_score(c,pat,t),leaky_score(changed,pat,t)
 with pytest.raises(AssertionError):np.testing.assert_allclose(v0,v1,rtol=0,atol=1e-12)
 np.testing.assert_allclose(v1-v0,.35,rtol=0,atol=1e-12)

def test_leaky_interpolation_fails_generated_cohort_gate():
    from conftest import cfg_with
    from restest.data import dev_cohort
    c=dev_cohort(cfg_with({}),1);D=180
    p=np.arange(c.n);t=np.full(c.n,D-1);keep=(c.end_day>=D)&np.array([np.any(c.d_day[c.d_pat==i]<D) and np.any(c.d_day[c.d_pat==i]>=D) for i in p]);p=p[keep];t=t[keep]
    assert len(p)>20
    changed=replace_draws(c,c.d_pat,c.d_day,c.d_logcr+np.where(c.d_day>=D,.7,0.));v0,v1=leaky_score(c,p,t),leaky_score(changed,p,t)
    with pytest.raises(AssertionError):np.testing.assert_allclose(v0,v1,rtol=0,atol=1e-12)
    assert (np.abs(v1-v0)>1e-9).mean()>.5
