#!/usr/bin/env python
"""Summaries of the review run (DECISIONS D14): results/review/raw -> results/review/tables.

    python scripts/review_report.py               # all tables + key numbers (review_numbers.json)
    python scripts/review_report.py --repro-only  # exact-reproduction check of the core grid only

Tables (CSV):
  repro_check.csv          core records of the review run vs the main run (must be identical)
  monitoring_summary.csv   per scenario x method x strategy x metric: mean, SD, MCSE (true and study window)
  monitoring_paired.csv    CUSUM minus each method, paired by replicate (true-window sensitivity)
  detector_validation.csv  detectors: internal (CV) vs true study-window sensitivity and per-draw AUROC
  landmark_errors.csv      pooled and time-stratified AUROC: truth, estimate - truth (mean, SD), CI coverage
  ranking_ts.csv           CV method choice on the time-stratified AUROC
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as ds

ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "results" / "review"
FULL = ROOT / "results" / "full"
TAB = REV / "tables"
MAIN_MON = ["lr", "lgbm", "hybrid", "cusum", "rcv"]
DETS = [f"{l}_{y}{s}" for l in ("lr", "lgbm", "hyb") for y in ("d14", "prod") for s in ("", "_nc")]
SUPERVISED = ["lr", "lgbm", "hybrid"]
LM_METHODS = ["calendar", "lr", "lgbm", "cusum", "hybrid", "rcv"]
STRATS = ["apparent", "split", "cv", "cv_fold", "rcv", "boot"]
KEYS = ["scenario", "rep", "horizon", "method", "strategy", "metric"]


def load(raw: Path, filt=None, columns=None) -> pd.DataFrame:
    return ds.dataset(str(raw), format="parquet").to_table(filter=filt, columns=columns).to_pandas()


def k_of(s: str) -> int:
    return int(s.rsplit("_K", 1)[1])


def arm_of(s: str) -> str:
    return s.rsplit("_K", 1)[0]


# --------------------------------------------------------------------------- A. reproduction
def repro_check() -> pd.DataFrame:
    rows = []
    for k in (5, 10, 20, 40):
        sc = f"core_K{k}"
        new_dir, old_dir = REV / "raw" / sc, FULL / "raw" / sc
        reps = sorted(set(p.name for p in new_dir.glob("rep_*.parquet")) & set(p.name for p in old_dir.glob("rep_*.parquet")))
        if not reps:
            continue
        old = pd.concat([pd.read_parquet(old_dir / r) for r in reps], ignore_index=True)
        new = pd.concat([pd.read_parquet(new_dir / r) for r in reps], ignore_index=True)
        old = old[old.strategy != "_timing"]
        m = old.merge(new, on=KEYS, how="left", suffixes=("_o", "_n"), indicator=True)
        diff = {}
        for col in ("value", "true", "true_alt", "ci_lo", "ci_hi"):
            a, b = m[f"{col}_o"].to_numpy(float), m[f"{col}_n"].to_numpy(float)
            diff[col] = int((~((a == b) | (np.isnan(a) & np.isnan(b)))).sum())
        rows.append({"scenario": sc, "replicates": len(reps), "records": len(old),
                     "missing": int((m["_merge"] != "both").sum()), **{f"diff_{c}": v for c, v in diff.items()}})
    out = pd.DataFrame(rows)
    out.to_csv(TAB / "repro_check.csv", index=False)
    return out


# --------------------------------------------------------------------------- B. monitoring
MON_METRICS = ["sens", "fa_py", "lead", "burden_py", "lead0_mean", "alarm_draws_py"]


def monitoring(raw: pd.DataFrame):
    m = raw[raw.metric.isin(MON_METRICS) & (raw.strategy.isin(["mon_true", "refr30@0.5"])
                                            | raw.strategy.str.startswith("amoc@"))].copy()
    g = m.groupby(["scenario", "method", "strategy", "metric"])
    s = g.agg(n=("value", "count"), mean=("value", "mean"), sd=("value", "std"), median=("value", "median"),
              mean_study=("true_alt", "mean"), sd_study=("true_alt", "std"),
              median_study=("true_alt", "median")).reset_index()
    s["mcse"] = s["sd"] / np.sqrt(s["n"])
    s["mcse_study"] = s["sd_study"] / np.sqrt(s["n"])
    s.to_csv(TAB / "monitoring_summary.csv", index=False, float_format="%.5f")

    sens = m[m.metric == "sens"]
    rows = []
    for col, window in (("value", "true"), ("true_alt", "study")):
        p = sens.pivot_table(index=["scenario", "strategy", "rep"], columns="method", values=col)
        if "cusum" not in p:
            continue
        for meth in p.columns:
            if meth == "cusum":
                continue
            d = (p["cusum"] - p[meth]).dropna()
            gg = d.groupby(level=[0, 1])
            rows.append(pd.DataFrame({"window": window, "method": meth, "n": gg.size(), "mean_diff": gg.mean(),
                                      "mcse": gg.std() / np.sqrt(gg.size()),
                                      "p_cusum_higher": (d > 0).groupby(level=[0, 1]).mean()}).reset_index())
    paired = pd.concat(rows, ignore_index=True)
    paired.to_csv(TAB / "monitoring_paired.csv", index=False, float_format="%.5f")
    return s, paired


def detector_validation(raw: pd.DataFrame) -> pd.DataFrame:
    d = raw[raw.method.isin(DETS + SUPERVISED + ["cusum", "rcv"])]
    rows = []
    mc = d[(d.strategy == "mon_cv") & (d.metric == "sens")].copy()
    mc["err"] = mc["value"] - mc["true_alt"]
    for (sc, meth), g in mc.groupby(["scenario", "method"]):
        rows.append({"scenario": sc, "method": meth, "what": "sens_study_cv", "n": len(g),
                     "mean_est": g.value.mean(), "mean_true": g.true_alt.mean(), "bias": g.err.mean(),
                     "sd_err": g.err.std(), "rmse": float(np.sqrt((g.err ** 2).mean()))})
    da = d[(d.metric == "det_auroc") & d.strategy.isin(["apparent", "cv"])].copy()
    da["err"] = da["value"] - da["true"]
    for (sc, meth, st), g in da.groupby(["scenario", "method", "strategy"]):
        rows.append({"scenario": sc, "method": meth, "what": f"det_auroc_{st}", "n": len(g),
                     "mean_est": g.value.mean(), "mean_true": g["true"].mean(), "bias": g.err.mean(),
                     "sd_err": g.err.std(), "rmse": float(np.sqrt((g.err ** 2).mean()))})
    out = pd.DataFrame(rows)
    out.to_csv(TAB / "detector_validation.csv", index=False, float_format="%.5f")
    return out


# --------------------------------------------------------------------------- D. landmark AUROC (pooled / stratified)
def landmark(raw: pd.DataFrame):
    lm = raw[(raw.horizon == 30) & raw.metric.isin(["auroc", "auroc_ts"]) & raw.method.isin(LM_METHODS)].copy()
    tru = lm[lm.strategy == "true"]
    est = lm[lm.strategy.isin(STRATS)].copy()
    est["err"] = est["value"] - est["true"]
    est["cover"] = np.where(est.ci_lo.notna(), (est.ci_lo <= est["true"]) & (est["true"] <= est.ci_hi), np.nan)
    g = est.groupby(["scenario", "method", "metric", "strategy"])
    s = g.agg(n=("err", "count"), mean_est=("value", "mean"), mean_true=("true", "mean"), bias=("err", "mean"),
              sd_err=("err", "std"), coverage=("cover", "mean")).reset_index()
    s["rmse"] = g["err"].apply(lambda e: float(np.sqrt((e ** 2).mean()))).to_numpy()
    s["mcse_bias"] = s["sd_err"] / np.sqrt(s["n"])
    t = tru.groupby(["scenario", "method", "metric"]).agg(n=("value", "count"), mean=("value", "mean"),
                                                           sd=("value", "std")).reset_index()
    t["strategy"] = "true"
    s = pd.concat([s, t.rename(columns={"mean": "mean_true"})], ignore_index=True)
    s.to_csv(TAB / "landmark_errors.csv", index=False, float_format="%.5f")

    # CV method choice on each metric: P(CV picks the truly best), regret
    rows = []
    for metric in ("auroc", "auroc_ts"):
        x = lm[lm.metric == metric]
        tv = x[x.strategy == "true"].pivot_table(index=["scenario", "rep"], columns="method", values="value")
        # pooled out-of-fold predictions cannot estimate the time-stratified AUROC (within a landmark day the
        # scores differ only between fold models), so choose on it by the mean of fold-wise estimates
        st = "cv_fold" if metric == "auroc_ts" else "cv"
        cv = x[x.strategy == st].pivot_table(index=["scenario", "rep"], columns="method", values="value")
        cand = [m for m in LM_METHODS if m in tv and m in cv and not (metric == "auroc_ts" and m == "calendar")]
        tv, cv = tv[cand].dropna(), cv[cand].dropna()
        idx = tv.index.intersection(cv.index)
        tv, cv = tv.loc[idx], cv.loc[idx]
        best, pick = tv.idxmax(axis=1), cv.idxmax(axis=1)
        regret = tv.max(axis=1) - tv.to_numpy()[np.arange(len(tv)), [tv.columns.get_loc(c) for c in pick]]
        df = pd.DataFrame({"correct": best == pick, "regret": regret, "best": best, "pick": pick})
        for sc, gg in df.groupby(level=0):
            row = {"scenario": sc, "metric": metric, "n": len(gg), "p_correct": gg.correct.mean(),
                   "regret": gg.regret.mean(), "chance": 1.0 / len(cand)}
            for mth in cand:
                row[f"best_{mth}"] = (gg.best == mth).mean()
                row[f"pick_{mth}"] = (gg.pick == mth).mean()
            rows.append(row)
    rk = pd.DataFrame(rows)
    rk.to_csv(TAB / "ranking_ts.csv", index=False, float_format="%.4f")
    return s, rk


# --------------------------------------------------------------------------- key numbers
def key_numbers(mon, paired, dval, lms, rk, repro) -> dict:
    out = {}
    if repro is not None and len(repro):
        out["repro"] = {"replicates": int(repro.replicates.sum()), "records": int(repro.records.sum()),
                        "differing": int(repro[[c for c in repro if c.startswith("diff_") or c == "missing"]].to_numpy().sum())}
    ms = mon[(mon.metric == "sens")]
    scen = sorted(ms.scenario.unique(), key=lambda s: (arm_of(s), k_of(s)))
    tab = {}
    for sc in scen:
        x = ms[ms.scenario == sc]
        row = {}
        for strat in ("mon_true", "refr30@0.5"):
            y = x[x.strategy == strat].set_index("method")
            if "cusum" not in y.index:
                continue
            sup = y.loc[[m for m in SUPERVISED if m in y.index]]
            det = y.loc[[m for m in DETS if m in y.index]]
            row[strat] = {
                "n": int(y.loc["cusum", "n"]),
                "cusum": round(float(y.loc["cusum", "mean"]), 4),
                "cusum_study": round(float(y.loc["cusum", "mean_study"]), 4),
                "best_main_ml": [sup["mean"].idxmax(), round(float(sup["mean"].max()), 4)] if len(sup) else None,
                "best_detector": [det["mean"].idxmax(), round(float(det["mean"].max()), 4)] if len(det) else None,
                "best_detector_study": [det["mean_study"].idxmax(), round(float(det["mean_study"].max()), 4)] if len(det) else None,
            }
            if len(det):
                pr = paired[(paired.scenario == sc) & (paired.strategy == strat) & (paired.window == "true")
                            & (paired.method == det["mean"].idxmax())]
                if len(pr):
                    row[strat]["diff_vs_best_detector"] = [round(float(pr.mean_diff.iloc[0]), 4),
                                                           round(float(pr.mcse.iloc[0]), 4)]
        tab[sc] = row
    out["monitoring"] = tab
    return out


def main() -> int:
    global REV, FULL, TAB
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repro-only", action="store_true")
    ap.add_argument("--run", type=Path, default=REV, help="review run folder")
    ap.add_argument("--main-run", type=Path, default=FULL, help="paired main run folder")
    args = ap.parse_args()
    REV, FULL, TAB = args.run, args.main_run, args.run / "tables"
    TAB.mkdir(parents=True, exist_ok=True)
    repro = repro_check()
    print(repro.to_string(index=False))
    if args.repro_only:
        return 0
    cols = ["scenario", "rep", "horizon", "method", "strategy", "metric", "value", "true", "true_alt", "ci_lo", "ci_hi"]
    raw = load(REV / "raw", ds.field("strategy") != "_timing", cols)
    mon, paired = monitoring(raw)
    dval = detector_validation(raw)
    lms, rk = landmark(raw)
    kn = key_numbers(mon, paired, dval, lms, rk, repro)
    (TAB / "review_numbers.json").write_text(json.dumps(kn, indent=1, default=float), encoding="utf-8")
    print(json.dumps(kn, indent=1, default=float)[:6000])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
