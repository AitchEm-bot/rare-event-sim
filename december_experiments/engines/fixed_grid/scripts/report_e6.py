"""E6 pilot power/decision summaries. No exact-null type-I claim for no-signal arms."""
from pathlib import Path
import argparse,sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from run_e6 import configs,verify_e5
from run_e5 import configs as e5_configs

def rate(mask,values):
    mask=np.asarray(mask,dtype=bool); values=np.asarray(values,dtype=bool)
    n=int(mask.sum()); hits=int((mask&values).sum())
    if n==0:return dict(n=0,hits=0,rate=np.nan,mcse=np.nan,ci_lo=np.nan,ci_hi=np.nan)
    p=hits/n; ci=binomtest(hits,n).proportion_ci(confidence_level=.95,method="exact")
    return dict(n=n,hits=hits,rate=p,mcse=np.sqrt(p*(1-p)/n),ci_lo=ci.low,ci_hi=ci.high)

def rates_for(g,reference_col):
    r=g[reference_col].to_numpy(float)
    lo=g.ci_lo.to_numpy(float);hi=g.ci_hi.to_numpy(float)
    defined=np.isfinite(lo)&np.isfinite(hi)&(lo<=hi)
    pos=defined&(lo>0); neg=defined&(hi<0)
    valid=np.isfinite(r)
    nonzero=valid&(r!=0); correct=(pos&(r>0))|(neg&(r<0))
    wrong=(pos&(r<0))|(neg&(r>0))
    metrics={
        "interval_defined":(np.ones(len(r),bool),defined),
        "decisive":(valid,pos|neg),
        "correct_decisive":(nonzero,correct),
        "correct_decisive_positive_ref":(valid&(r>0),pos),
        "correct_decisive_negative_ref":(valid&(r<0),neg),
        "sign_agreement_if_decisive":(nonzero&(pos|neg),correct),
        "wrong_direction":(nonzero,wrong),
        "false_superiority_nonpositive_ref":(valid&(r<=0),pos),
        "decisive_near_zero_ref":(valid&(np.abs(r)<=.01),pos|neg),
        "coverage_conditional":(valid&defined,(lo<=r)&(r<=hi)),
        "coverage_unconditional":(valid,defined&(lo<=r)&(r<=hi)),
    }
    out={}
    for name,(mask,val) in metrics.items():
        for k,v in rate(mask,val).items():out[f"{name}_{k}"]=v
    out["reference_mean"]=g[reference_col].mean();out["reference_n"]=int(valid.sum())
    # Burden check on reference corresponding to the comparison.
    if g.metric.iloc[0]=="sensitivity":
        a,b=("split_test_burden_a","split_test_burden_b") if reference_col=="reference_split" else ("test_burden_a","test_burden_b")
        out["detector_test_burden"]=g[a].mean();out["cusum_test_burden"]=g[b].mean()
        out["burden_gate"]=bool(.45<=out["detector_test_burden"]<=.58 and .49<=out["cusum_test_burden"]<=.51)
    else:out["burden_gate"]=True
    # Pilot cannot establish passage of E6 claim gate; direction threshold is descriptive.
    p=out["correct_decisive_rate"];l=out["correct_decisive_ci_lo"];u=out["correct_decisive_ci_hi"]
    out["reaches_80_percent_point_estimate"]=bool(np.isfinite(p) and p>=.8)
    if not np.isfinite(p):out["threshold_80_assessment"]="undefined"
    elif l>=.8:out["threshold_80_assessment"]="above_or_equal_80_with_interval"
    elif u<.8:out["threshold_80_assessment"]="below_80_with_interval"
    else:out["threshold_80_assessment"]="uncertain"
    out["comparative_claim_status"]="pilot_only" if len(g)<250 else "requires_coverage_and_burden_review"
    return out

def read_grid(run,cfgs,n):
    expected={(c["scenario"]["name"],i) for c in cfgs for i in range(1,n+1)}
    files=sorted((Path(run)/"raw").glob("*/rep_*.parquet"))
    actual={(f.parent.name,int(f.stem.split("_")[-1])) for f in files}
    if actual!=expected or len(files)!=len(expected):raise ValueError(f"Incomplete or unexpected run {run}: {len(files)} / {len(expected)}")
    data=pd.concat([pd.read_parquet(f) for f in files],ignore_index=True)
    keys=["scenario","rep","pair","strategy","rule","window","protocol"]
    if data.duplicated(keys).any() or not (data.groupby(["scenario","rep"]).size()==28).all():
        raise ValueError("Unexpected record keys")
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--run",type=Path,required=True);p.add_argument("--e5",type=Path,required=True)
    args=p.parse_args();verify_e5(args.e5)
    cfgs=e5_configs()+configs()
    e5=read_grid(args.e5,e5_configs(),500).assign(stage="E5_full")
    e6=read_grid(args.run,configs(),50).assign(stage="E6_pilot")
    d=pd.concat([e5,e6],ignore_index=True)
    spec={c["scenario"]["name"]:(c["cohort"]["n_patients"],c["cohort"]["n_events"],c["events"]["subclinical_fraction"]==1.0) for c in cfgs}
    rows=[]
    groups=["stage","scenario","pair","strategy","rule","window","metric","protocol"]
    for key,g in d.groupby(groups,dropna=False):
        rec=dict(zip(groups,key));n,k,null=spec[rec["scenario"]]
        rec.update(N=n,K=k,negative_control=null,event_proportion=k/n,n_replicates=len(g))
        for ref in (["reference","reference_split"] if rec["strategy"]=="split" else ["reference"]):
            row={**rec,"reference_target":ref,**rates_for(g,ref)}
            rows.append(row)
    s=pd.DataFrame(rows)
    out=args.run/"tables";out.mkdir(exist_ok=True)
    s.to_csv(out/"decision_rates.csv",index=False)
    # Separate fixed-prevalence curve: all new pilot rows and the K20 E5 anchor.
    s[np.isclose(s.event_proportion,.10)].to_csv(out/"fixed_prevalence_curve.csv",index=False)
    print(f"{len(e5)} E5 and {len(e6)} E6 comparison records; {len(s)} grouped summaries. E6 remains pilot-only.")
if __name__=="__main__": main()
