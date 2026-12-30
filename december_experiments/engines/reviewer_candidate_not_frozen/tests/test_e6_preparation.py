"""Lightweight E6 configuration and inference tests; no large simulation."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import pytest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from run_e6 import configs,verify_e5
from report_e6 import rate,rates_for

def test_scenarios():
    c=configs()
    assert len(c)==6 and len({x["scenario"]["name"] for x in c})==6
    assert sorted((x["cohort"]["n_patients"],x["cohort"]["n_events"]) for x in c)==[(400,40),(400,40),(800,80),(800,80),(1600,160),(1600,160)]
    assert sum(x["events"]["subclinical_fraction"]==1 for x in c)==3
    assert all(x["analysis"]["primary_horizon"]==30 and x["validation"]["ci_bootstrap_B"]==1000 for x in c)

def test_gate_refuses_incomplete_e5(tmp_path):
    with pytest.raises(ValueError,match="exit"):verify_e5(tmp_path)
    d=tmp_path/"e5_full";d.mkdir();(tmp_path/"e5_full.exit").write_text("0")
    with pytest.raises(ValueError,match="3,500"):verify_e5(d)

def test_directional_decisions():
    # correct positive, correct negative, abstain, wrong, undefined, exact zero, missing reference
    g=pd.DataFrame(dict(reference=[.1,-.1,.1,-.1,.2,0,np.nan],
                        ci_lo=[.01,-.4,-.1,.1,np.nan,.1,.1],
                        ci_hi=[.3,-.01,.2,.4,np.nan,.2,.2],metric="auroc"))
    r=rates_for(g,"reference")
    assert r["correct_decisive_n"]==5 and r["correct_decisive_hits"]==2
    assert r["sign_agreement_if_decisive_n"]==3 and r["sign_agreement_if_decisive_hits"]==2
    assert r["false_superiority_nonpositive_ref_n"]==3 and r["false_superiority_nonpositive_ref_hits"]==2
    assert r["interval_defined_hits"]==6 and r["comparative_claim_status"]=="pilot_only"
    assert r["correct_decisive_rate"]==.4

def test_empty_and_boundary_interval():
    assert np.isnan(rate([False],[True])["rate"])
    a=rate([True]*10,[True]*10)
    assert a["rate"]==1 and a["ci_lo"]<.8 and a["ci_hi"]==1
