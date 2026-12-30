#!/usr/bin/env python
"""Print every number quoted in the paper text / RESULTS.md from the final run (audit aid).

    python scripts/text_numbers.py [--run results/full]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import report as R    # noqa: E402

METHODS = ["calendar", "lr", "lgbm", "hybrid", "cusum", "rcv"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=Path, default=ROOT / "results" / "full")
    args = ap.parse_args()
    td = args.run / "tables"
    e = pd.read_csv(td / "summary_estimates.csv")
    t = pd.read_csv(td / "summary_truth.csv")
    r = pd.read_csv(td / "summary_ranking.csv")
    out = {}
    core = [f"core_K{k}" for k in (5, 10, 20, 40)]
    # true AUROC and SD by K
    x = t[(t.metric == "auroc") & (t.strategy == "true") & (t.horizon == 30) & t.scenario.isin(core)]
    out["true_auroc_mean"] = x.pivot_table(index="scenario", columns="method", values="mean").round(3).to_dict()
    out["true_auroc_sd"] = x.pivot_table(index="scenario", columns="method", values="sd").round(3).to_dict()
    for st in ("apparent", "split", "cv", "cv_fold", "rcv", "boot"):
        y = e[(e.metric == "auroc") & (e.strategy == st) & (e.horizon == 30) & e.scenario.isin(core)]
        out[f"bias_{st}"] = y.pivot_table(index="scenario", columns="method", values="bias").round(3).to_dict()
        out[f"sd_{st}"] = y.pivot_table(index="scenario", columns="method", values="sd_est").round(3).to_dict()
        out[f"rmse_{st}"] = y.pivot_table(index="scenario", columns="method", values="rmse").round(3).to_dict()
        if st in ("split", "cv", "cv_fold"):
            out[f"cov_{st}"] = y.pivot_table(index="scenario", columns="method", values="coverage").round(3).to_dict()
            out[f"covexp_{st}"] = y.pivot_table(index="scenario", columns="method", values="cov_exp").round(3).to_dict()
            out[f"width_{st}"] = y.pivot_table(index="scenario", columns="method", values="width").round(3).to_dict()
    mc = e[(e.metric == "auroc") & e.scenario.isin(core) & e.strategy.isin(["apparent", "split", "cv", "cv_fold", "rcv", "boot"])]
    out["max_mcse_bias_core"] = mc.groupby("strategy")["mcse_bias"].max().round(4).to_dict()
    out["max_mcse_cov_core"] = float(mc["mcse_cov"].max())
    # calibration
    c = t[(t.strategy == "true") & t.metric.isin(["slope", "citl"]) & (t.horizon == 30) & t.scenario.isin(core)]
    for col in ("median", "q250", "q750"):
        out[f"true_cal_{col}"] = c.pivot_table(index=["metric", "scenario"], columns="method", values=col).round(2).to_dict()
    cs = e[(e.metric == "slope") & (e.horizon == 30) & e.scenario.isin(core)]
    out["slope_est_median"] = cs.pivot_table(index=["strategy", "scenario"], columns="method", values="med_est").round(2).to_dict()
    # ranking
    rr = r[r.scenario.isin(core) & (r.horizon == 30)].set_index("scenario")
    out["ranking"] = rr[[c for c in rr.columns if c in ("p_correct", "regret", "tau", "flip_lgbm_vs_lr",
                                                        "flip_lr_vs_calendar", "sel_calendar", "best_calendar",
                                                        "best_hybrid", "mcse_p_correct")]].round(3).to_dict()
    # monitoring
    m = t[t.scenario.isin(core + ["nullsignal_K5", "nullsignal_K20"]) & (t.strategy == "mon_true")]
    out["mon_mean"] = m.pivot_table(index=["metric", "scenario"], columns="method", values="mean").round(3).to_dict()
    out["mon_mean_study"] = m.pivot_table(index=["metric", "scenario"], columns="method", values="mean_alt").round(3).to_dict()
    ld = m[m.metric == "lead"]
    out["lead_median"] = ld.pivot_table(index="scenario", columns="method", values="median").to_dict()
    out["lead_median_study"] = ld.pivot_table(index="scenario", columns="method", values="median_alt").to_dict()
    mi = e[e.scenario.isin(core) & e.strategy.isin(["mon_cv", "mon_apparent"]) & (e.metric == "sens")]
    out["mon_internal_sens"] = mi.pivot_table(index=["strategy", "scenario"], columns="method", values="mean_est").round(3).to_dict()
    a = t[t.scenario.isin(core) & t.strategy.str.startswith("amoc@") & (t.metric == "sens")]
    out["amoc_sens"] = a.pivot_table(index=["scenario", "strategy"], columns="method", values="mean").round(3).to_dict()
    # raw-replicate quantities for core K
    raw = {}
    for sc in core:
        df = R.load_scenario(args.run, sc)
        tr = df[(df.strategy == "true") & (df.metric == "auroc") & (df.horizon == 30)]
        piv = tr.pivot_table(index="rep", columns="method", values="value")
        cv = df[(df.strategy == "cv") & (df.metric == "auroc") & (df.horizon == 30) & (df.method == "lr")]["value"]
        sp = df[(df.strategy == "split") & (df.metric == "auroc") & (df.horizon == 30) & (df.method == "lr")]["value"]
        pos = df[(df.method == "_meta") & (df.metric == "n_pos_instances") & (df.horizon == 30)]["value"]
        rows = df[(df.method == "_meta") & (df.metric == "n_instances") & (df.horizon == 30)]["value"]
        hi = cv >= 0.70
        cvrep = df[(df.strategy == "cv") & (df.metric == "auroc") & (df.horizon == 30) & (df.method == "lr")].set_index("rep")["value"]
        trrep = piv["lr"]
        raw[sc] = {
            "n_reps": int(df["rep"].nunique()),
            "calendar_true_below_0.5": round(float((piv["calendar"] < 0.5).mean()), 3),
            "lr_true_below_0.5": round(float((piv["lr"] < 0.5).mean()), 3),
            "lr_below_calendar": round(float((piv["lr"] < piv["calendar"]).mean()), 3),
            "lgbm_below_calendar": round(float((piv["lgbm"] < piv["calendar"]).mean()), 3),
            "hybrid_below_calendar": round(float((piv["hybrid"] < piv["calendar"]).mean()), 3),
            "lr_cv_q025_q975": [round(float(cv.quantile(0.025)), 2), round(float(cv.quantile(0.975)), 2)],
            "lr_split_q025_q975": [round(float(sp.quantile(0.025)), 2), round(float(sp.quantile(0.975)), 2)],
            "lr_cv_share_ge_0.70": round(float(hi.mean()), 3),
            "lr_true_mean_when_cv_ge_0.70": round(float(trrep[cvrep.index[cvrep >= 0.70]].mean()), 3),
            "lr_cv_share_below_0.5": round(float((cv < 0.5).mean()), 3),
            "pos_rows_mean": round(float(pos.mean()), 1), "pos_rows_min": float(pos.min()),
            "rows_mean": round(float(rows.mean()), 0),
        }
    out["raw"] = raw

    def fix(o):
        if isinstance(o, dict):
            return {("|".join(map(str, k)) if isinstance(k, tuple) else str(k)): fix(v) for k, v in o.items()}
        if isinstance(o, list):
            return [fix(v) for v in o]
        return o

    out = fix(out)
    (td / "text_numbers.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    print(json.dumps(out["raw"], indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
