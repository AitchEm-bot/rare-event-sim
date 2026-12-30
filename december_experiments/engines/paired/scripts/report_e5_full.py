"""Report the approved E5 full experiment; refuse incomplete grids by default."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from report_e5 import summarize,mean_se
from run_e5 import NAMES

def replay(original,full,keys,tag):
    j=original.merge(full,on=keys,suffixes=("_old","_new"),validate="one_to_one")
    if len(j)!=len(original):raise ValueError(f"{tag}: missing pilot rows")
    recs=[]
    for c in original.columns.difference(keys):
        a=j[c+"_old"]; b=j[c+"_new"]
        if pd.api.types.is_numeric_dtype(a) and not pd.api.types.is_bool_dtype(a):
            eq=np.isclose(a,b,rtol=0,atol=1e-12,equal_nan=True);delta=(a-b).abs().max()
        else: eq=a.eq(b)|(a.isna()&b.isna());delta=np.nan
        recs.append({"pilot":tag,"column":c,"n":len(a),"n_match":int(eq.sum()),"max_abs_diff":delta})
    return recs

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,required=True)
    p.add_argument("--original",type=Path,required=True)
    p.add_argument("--calibration",type=Path,required=True)
    args=p.parse_args()
    files=sorted((args.run/"raw").glob("*/*.parquet"))
    if len(files)!=3500:raise SystemExit(f"Expected 3500 replicate files, got {len(files)}")
    d=pd.concat([pd.read_parquet(f) for f in files],ignore_index=True)
    keys=["scenario","rep","pair","strategy","rule","window","protocol"]
    assert not d.duplicated(keys).any() and (d.groupby(["scenario","rep"]).size()==28).all()
    assert set(d.scenario)==set(NAMES) and all(set(g.rep)==set(range(1,501)) for _,g in d.groupby("scenario"))
    out=args.run/"tables";out.mkdir(exist_ok=True)
    prior=pd.read_csv(args.original); prior["protocol"]=np.where(prior.metric=="auroc","landmark","oof")
    cal=pd.read_csv(args.calibration).drop(columns=["rep_group"],errors="ignore")
    rr=replay(prior,d,keys,"initial")+replay(cal,d,keys,"calibration")
    pd.DataFrame(rr).to_csv(out/"pilot_replay.csv",index=False)
    if any(x["n"]!=x["n_match"] for x in rr):raise ValueError("Pilot replay mismatch; investigate before reporting")
    d.to_csv(out/"replicate_records.csv",index=False)
    d.groupby("scenario").rep.nunique().rename("n_replicates").to_csv(out/"inventory.csv")
    a=pd.concat([d.assign(rep_group="all_500"),d[d.rep>20].assign(rep_group="postpilot_480")],ignore_index=True)
    groups=["scenario","pair","strategy","rule","window","metric","protocol","rep_group"]
    s=a.groupby(groups,dropna=False).apply(summarize,include_groups=False).reset_index()
    s.to_csv(out/"summary.csv",index=False)
    # Same evaluation target for sensitivity comparison, no post-test recalibration.
    b=a[(a.window=="study")&(a.metric=="sensitivity")].copy()
    b["detector"]=np.where(b.strategy=="cv",b.test_burden_a,b.split_test_burden_a)
    b["cusum"]=np.where(b.strategy=="cv",b.test_burden_b,b.split_test_burden_b)
    b["error_detector"]=(b.detector-.5).abs();b["error_cusum"]=(b.cusum-.5).abs()
    b["gap"]=b.detector-b.cusum
    b["detector_in_range"]=b.detector.between(.45,.58)
    b["cusum_in_range"]=b.cusum.between(.49,.51)
    b["sensitivity_detector"]=np.where(b.strategy=="cv",b.independent_detector_sensitivity,b.split_detector_sensitivity)
    b["sensitivity_cusum"]=np.where(b.strategy=="cv",b.independent_cusum_sensitivity,b.split_cusum_sensitivity)
    rows=[]
    for key,g in b.groupby(["scenario","strategy","rule","rep_group","protocol"]):
        rec=dict(zip(["scenario","strategy","rule","rep_group","protocol"],key));rec["n"]=len(g)
        for v in ["detector","cusum","error_detector","error_cusum","gap","detector_in_range","cusum_in_range","sensitivity_detector","sensitivity_cusum"]:
            rec[v],rec[v+"_mcse"],_=mean_se(g[v])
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
    print(f"{len(files)} replicates, {len(d)} comparison records; original and calibration pilot checks passed")
if __name__=="__main__":main()
