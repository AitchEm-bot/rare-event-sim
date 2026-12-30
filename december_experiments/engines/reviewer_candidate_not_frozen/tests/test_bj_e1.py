import numpy as np
from conftest import cfg_with
from restest.data import dev_cohort

def test_combined_trigger_retest_preserves_onset_and_censors():
    a=cfg_with({'cohort':{'n_events':40},'schedule':{'frequency':'sparse'},'events':{'diagnosis':'triggered'}})
    b=cfg_with({'cohort':{'n_events':40},'schedule':{'frequency':'sparse','retest':{'enabled':True}},'events':{'diagnosis':'triggered'}})
    for rep in range(1,5):
        u=dev_cohort(a,rep);v=dev_cohort(b,rep);w=dev_cohort(b,rep)
        assert v.n_events==40 and np.array_equal(u.event,v.event)
        assert np.allclose((u.event_day-u.prodrome_len)[u.event],(v.event_day-v.prodrome_len)[v.event])
        assert np.all(v.d_day<=v.end_day[v.d_pat]) and np.all(v.t_day<=v.end_day[v.t_pat])
        assert np.all(np.diff(v.d_key)>0) and np.array_equal(v.d_key,w.d_key) and np.array_equal(v.d_cr,w.d_cr)
        assert np.all(v.event_day[v.event]<=u.event_day[u.event])
        for i in np.flatnonzero(v.d_retest):
            pat,day=v.d_pat[i],v.d_day[i];start,stop=v.pat_start[pat],v.pat_stop[pat];sel=np.arange(start,stop);orig=sel[~v.d_retest[sel]]
            assert len(orig)>=3;baseline=np.exp(np.log(v.d_cr[orig[:3]]).mean());eligible=orig[3:];candidate=eligible[(day-v.d_day[eligible]>=3)&(day-v.d_day[eligible]<=7)]
            assert np.any(v.d_cr[candidate]>=1.2*baseline-1e-10)

def test_retest_with_correlated_noise_still_rejected():
    import pytest
    cfg=cfg_with({'measurement':{'ar_fraction':0.5},'schedule':{'retest':{'enabled':True}}})
    with pytest.raises(NotImplementedError):dev_cohort(cfg,1)
