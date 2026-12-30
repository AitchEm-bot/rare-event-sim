"""Ensure report counts reflect saved records even when metadata predates an extension."""
import pandas as pd
from restest import report as R

def test_report_uses_completed_replicate_count(tmp_path, monkeypatch):
    for name in ("table_core","table_calibration","table_monitoring","table_ranking","table_fidelity"):
        monkeypatch.setattr(R,name,lambda *a,**k: pd.DataFrame())
    S={"meta":{"core_K5":{"scenario":{"name":"core_K5","n_sim":500,"horizons":[14,30,60]}}},
       "reps":{"core_K5":1000}}
    assert R.write_tables(S,tmp_path)==["table1_scenarios"]
    result=pd.read_csv(tmp_path/"table1_scenarios.csv")
    assert result.loc[0,"n_sim"]==1000
