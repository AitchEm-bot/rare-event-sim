"""Summarise E5 replicate records; pilot outputs are not manuscript results."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

def mean_se(x):
    x=pd.Series(x).dropna().astype(float)
    return (x.mean(),x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else np.nan,len(x))

def summarize(g):
    good=g.interval_defined.astype(bool); valid=g.reference.notna()
    cover=(g.ci_lo<=g.reference)&(g.ci_hi>=g.reference)
    decisive=good&(g.call!=0)
    nonpos=valid&(g.reference<=0)
    wrong=decisive&valid&(np.sign(g.reference)!=g.call)
    d=g.estimate-g.reference
    out={"n":len(g),"n_interval":int(good.sum()),"n_reference":int(valid.sum()),
         "empirical_sd":d.std(ddof=1),"n_decisive":int(decisive.sum()),
         "n_nonpositive_ref":int(nonpos.sum()),"n_decisive_with_ref":int((decisive&valid).sum())}
    measures={
        "estimate":g.estimate,"reference":g.reference,"bias":d,
        "width":(g.ci_hi-g.ci_lo)[good],"interval_defined":good,
        "coverage_conditional":cover[good&valid],"coverage_unconditional":(cover&good)[valid],
        "decisive":decisive,"positive_call":g.call==1,"negative_call":g.call==-1,
        "correct_direction":(~wrong)[decisive&valid],"wrong_direction_unconditional":wrong[valid],
        "false_superiority":(g.call==1)[nonpos],"pick_complex":g.pick_complex,
        "selection_correct":((g.pick_complex&(g.reference>=0))|(~g.pick_complex&(g.reference<=0)))[valid],
        "point_selection_correct":((g.point_pick_complex&(g.reference>=0))|(~g.point_pick_complex&(g.reference<=0)))[valid],
        "regret":g.regret,"point_regret":g.point_regret,"paired_regret_difference":g.regret-g.point_regret,
        "n_bootstrap_defined":g.n_defined,
    }
    sp=g.reference_split.notna()
    measures["coverage_splitfit_conditional"]=((g.ci_lo<=g.reference_split)&(g.ci_hi>=g.reference_split))[good&sp]
    measures["splitfit_reference"]=g.reference_split[sp]
    measures["splitfit_bias"]=(g.estimate-g.reference_split)[sp]
    for k in ("internal_burden_a","internal_burden_b","test_burden_a","test_burden_b","split_test_burden_a","split_test_burden_b"):
        if k in g: measures[k]=g[k]
    for k,x in measures.items():
        out[k],out[k+"_mcse"],out[k+"_n"]=mean_se(x)
    return pd.Series(out)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--run",type=Path,required=True);args=p.parse_args()
    files=sorted((args.run/"raw").glob("*/rep_*.parquet"))
    if not files: raise SystemExit("No replicate results")
    data=pd.concat([pd.read_parquet(f) for f in files],ignore_index=True)
    keys=["scenario","rep","pair","strategy","rule","window"]
    if data.duplicated(keys).any() or not (data.groupby(["scenario","rep"]).size()==16).all(): raise ValueError("Unexpected keys or row count")
    summary=data.groupby(["scenario","pair","strategy","rule","window","metric"],dropna=False).apply(summarize,include_groups=False).reset_index()
    out=args.run/"tables";out.mkdir(exist_ok=True)
    data.to_csv(out/"replicate_records.csv",index=False)
    summary.to_csv(out/"summary.csv",index=False)
    data.groupby("scenario").rep.nunique().rename("n_replicates").to_csv(out/"inventory.csv")
    print(f"{len(files)} replicates; {len(data)} rows; {len(summary)} summary rows.")
if __name__=="__main__":main()
