"""Calibration sensitivity pilot summaries and fixed-range diagnostics."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from report_e5 import mean_se,summarize

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,required=True)
    p.add_argument("--original",type=Path,required=True,help="E5 pilot replicate_records.csv")
    args=p.parse_args();files=sorted((args.run/"raw").glob("*/*.parquet"))
    d=pd.concat([pd.read_parquet(f) for f in files],ignore_index=True)
    keys=["scenario","rep","pair","strategy","rule","window","protocol"]
    assert not d.duplicated(keys).any() and (d.groupby(["scenario","rep"]).size()==24).all()
    out=args.run/"tables";out.mkdir(exist_ok=True)
    orig=pd.read_csv(args.original).query("metric=='sensitivity'")
    key=keys[:-1]
    new=d.query("protocol=='oof' and rep<=10")
    x=orig.merge(new,on=key,suffixes=("_original","_replay"),validate="one_to_one")
    assert len(x)==len(orig)==len(new)
    check=[]
    for col in orig.columns.difference(key):
        a=x[col+"_original"];b=x[col+"_replay"]
        if pd.api.types.is_numeric_dtype(a) and not pd.api.types.is_bool_dtype(a):
            same=np.isclose(a,b,rtol=0,atol=1e-12,equal_nan=True)
            delta=(a-b).abs().max()
        else:
            same=a.eq(b)|(a.isna()&b.isna());delta=np.nan
        check.append({"column":col,"n":len(a),"n_matched":int(same.sum()),"max_abs_diff":delta})
    pd.DataFrame(check).to_csv(out/"original_replay.csv",index=False)
    if any(z["n"]!=z["n_matched"] for z in check): raise ValueError("Original pilot replay differs")
    d["rep_group"]=np.where(d.rep<=10,"repeat_1_10","new_11_20")
    d.to_csv(out/"replicate_records.csv",index=False)
    groups=["scenario","pair","strategy","rule","window","metric","protocol"]
    summary=d.groupby(groups,dropna=False).apply(summarize,include_groups=False).reset_index()
    summary.to_csv(out/"summary.csv",index=False)
    # Study-window CV and split rows: select reference trained on matching population.
    b=d[d.window=="study"].copy()
    b["detector"]=np.where(b.strategy=="cv",b.test_burden_a,b.split_test_burden_a)
    b["cusum"]=np.where(b.strategy=="cv",b.test_burden_b,b.split_test_burden_b)
    b["error_detector"]=(b.detector-.5).abs();b["error_cusum"]=(b.cusum-.5).abs()
    b["gap"]=b.detector-b.cusum
    b["detector_in_range"]=b.detector.between(.45,.58)
    b["cusum_in_range"]=b.cusum.between(.49,.51)
    b["sensitivity_detector"]=np.where(b.strategy=="cv",b.independent_detector_sensitivity,b.split_detector_sensitivity)
    b["sensitivity_cusum"]=np.where(b.strategy=="cv",b.independent_cusum_sensitivity,b.split_cusum_sensitivity)
    b=pd.concat([b,b.assign(rep_group="all_20")],ignore_index=True)
    rows=[]
    for key,g in b.groupby(["scenario","strategy","rule","rep_group","protocol"]):
        rec=dict(zip(["scenario","strategy","rule","rep_group","protocol"],key))
        rec["n"]=len(g)
        for v in ["detector","cusum","error_detector","error_cusum","gap","detector_in_range","cusum_in_range","sensitivity_detector","sensitivity_cusum"]:
            rec[v],rec[v+"_mcse"],_=mean_se(g[v])
            rec[v+"_sd"]=g[v].astype(float).std(ddof=1)
        rec["detector_mean_gate"]=.45<=rec["detector"]<=.58
        rec["cusum_mean_gate"]=.49<=rec["cusum"]<=.51
        rec["both_mean_gate"]=rec["detector_mean_gate"] and rec["cusum_mean_gate"]
        rows.append(rec)
    pd.DataFrame(rows).to_csv(out/"burden_summary.csv",index=False)
    idx=["scenario","rep","strategy","rule","rep_group"]
    w=b.pivot(index=idx,columns="protocol",values=["error_detector","detector","sensitivity_detector"])
    diff=pd.DataFrame({v:w[v]["fitted"]-w[v]["oof"] for v in ["error_detector","detector","sensitivity_detector"]}).reset_index()
    rows=[]
    for key,g in diff.groupby(["scenario","strategy","rule","rep_group"]):
        r=dict(zip(["scenario","strategy","rule","rep_group"],key))
        for v in ["error_detector","detector","sensitivity_detector"]:
            r[v+"_change"],r[v+"_change_mcse"],r["n"]=mean_se(g[v])
        rows.append(r)
    pd.DataFrame(rows).to_csv(out/"paired_change.csv",index=False)
    print(f"{len(files)} replicates, {len(d)} records; prior {len(x)} monitoring rows matched (atol=1e-12).")
if __name__=="__main__":main()
