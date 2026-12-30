#!/usr/bin/env python
"""Summaries, paper table and key numbers for the harmonised-episode analysis (DECISIONS D13).

    python scripts/harmonised_report.py            # reads results/harmonised/raw
    python scripts/harmonised_report.py --fill     # also fills %<<tab_harmonised>> in paper/main.tex

Outputs in results/harmonised/tables/:
  core.csv            core grid: mean (MCSE) of each monitoring metric by K, method, rule and burden target
  paired.csv          every scenario: CUSUM minus the ML model with the highest mean sensitivity in that
                      scenario and rule (paired per replicate), true-window sensitivity
  key_numbers.json    the numbers quoted in the paper
  paper_tab_harmonised.tex
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "results" / "harmonised"
ML = ["lr", "lgbm", "hybrid"]
NAMES = {"lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid", "cusum": "CUSUM", "rcv": "RCV rule"}
RULES = ["native", "run", "refr30"]


def load() -> pd.DataFrame:
    import pyarrow as pa
    import pyarrow.parquet as pq
    frames = []
    for d in sorted((OUT / "raw").iterdir()):
        files = sorted(d.glob("rep_*.parquet"))
        if files:
            frames.append(pa.concat_tables([pq.read_table(f) for f in files]).to_pandas())
    df = pd.concat(frames, ignore_index=True)
    sp = df["strategy"].str.split("@", expand=True)
    df["rule"], df["target"] = sp[0], sp[1].astype(float)
    return df


def core_table(df: pd.DataFrame) -> pd.DataFrame:
    c = df[df.scenario.str.startswith("core_")]
    g = c.groupby(["scenario", "method", "rule", "target", "metric"])["value"]
    s = g.agg(n="count", mean="mean", sd="std", median="median").reset_index()
    s["mcse"] = s["sd"] / np.sqrt(s["n"])
    s["K"] = s["scenario"].str.extract(r"K(\d+)").astype(int)
    return s


def paired(df: pd.DataFrame) -> pd.DataFrame:
    sens = df[df.metric == "sens"].pivot_table(index=["scenario", "rule", "target", "rep"],
                                               columns="method", values="value")
    rows = []
    for (scen, rule, tgt), d in sens.groupby(level=[0, 1, 2]):
        best = d[ML].mean().idxmax()
        diff = d["cusum"] - d[best]
        n = int(diff.notna().sum())
        mc = float(diff.std() / np.sqrt(n))
        m = float(diff.mean())
        rows.append({"scenario": scen, "rule": rule, "target": tgt, "n": n, "best_ml": best,
                     "cusum": float(d["cusum"].mean()), "best_ml_sens": float(d[best].mean()),
                     "diff": m, "mcse": mc,
                     "verdict": "cusum" if m > 2 * mc else ("ml" if m < -2 * mc else "tie")})
    return pd.DataFrame(rows)


def fmt(x, d=2):
    return f"{x:.{d}f}"


def latex_table(core: pd.DataFrame) -> str:
    c = core[core.target == 0.5]
    piv = c.pivot_table(index=["K", "method"], columns=["rule", "metric"], values="mean")
    lead = c[c.metric == "lead"].pivot_table(index=["K", "method"], columns="rule", values="median")
    lines = [
        r"\begin{table}[htbp]",
        r"\centering\scriptsize",
        r"\caption{Monitoring under harmonised alarm-episode rules (post hoc; core grid, thresholds recalibrated "
        r"without labels to 0.5 episodes per patient-year for every rule). \emph{Native}: the main-analysis rules "
        r"(reset CUSUM alarms each count; other methods' consecutive alarms merge), recomputed on the same fits. "
        r"\emph{Run}: every method thresholds a score (CUSUM its non-reset statistic) and consecutive alarmed draws "
        r"form one episode. \emph{30-day refractory}: each method's own alarms, with a patient's alarms at most "
        r"30 days apart forming one episode. Sensitivity in the prodrome-locked window and realised burden on the "
        r"test cohort (means over replicates); lead: median over replicates of the median lead (days). The RCV rule "
        r"is calibrated to the same burden here.}\label{tab:harmonised}",
        r"\begin{tabular}{@{}clrrrrrrrrr@{}}",
        r"\toprule",
        r" & & \multicolumn{3}{c}{Sensitivity (true window)} & \multicolumn{3}{c}{Burden per patient-year} "
        r"& \multicolumn{3}{c}{Lead (d)} \\",
        r"\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(lr){9-11}",
        r"$K$ & Method & Native & Run & 30-d refr. & Native & Run & 30-d refr. & Native & Run & 30-d refr. \\",
        r"\midrule",
    ]
    ks = sorted(piv.index.get_level_values(0).unique())
    order = ["lr", "lgbm", "hybrid", "cusum", "rcv"]
    for i, k in enumerate(ks):
        for j, m in enumerate(order):
            if (k, m) not in piv.index:
                continue
            r = piv.loc[(k, m)]
            cells = [fmt(r[(ru, "sens")]) for ru in RULES] + [fmt(r[(ru, "burden_py")]) for ru in RULES]
            cells += [f"{lead.loc[(k, m), ru]:.0f}" if np.isfinite(lead.loc[(k, m), ru]) else "--" for ru in RULES]
            first = rf"\multirow{{5}}{{*}}{{{k}}}" if j == 0 else ""
            lines.append(f"{first} & {NAMES[m]} & " + " & ".join(cells) + r" \\")
        if i < len(ks) - 1:
            lines.append(r"\midrule")
    lines += [r"\botrule", r"\end{tabular}", r"\end{table}"]
    return "\n".join(lines)


def key_numbers(core: pd.DataFrame, pdf: pd.DataFrame) -> dict:
    c5 = core[(core.target == 0.5) & (core.metric == "sens")]
    kn = {"core_sens_0.5": {}, "arms_verdicts_0.5": {}, "core_paired_0.5": {}, "amoc_core_verdicts": {}}
    for ru in RULES:
        x = c5[c5.rule == ru]
        kn["core_sens_0.5"][ru] = {
            m: [round(float(x[(x.method == m)]["mean"].min()), 3), round(float(x[(x.method == m)]["mean"].max()), 3)]
            for m in ["lr", "lgbm", "hybrid", "cusum", "rcv"]}
        a = pdf[(pdf.rule == ru) & (pdf.target == 0.5) & ~pdf.scenario.str.startswith("core_")]
        kn["arms_verdicts_0.5"][ru] = {**a["verdict"].value_counts().to_dict(), "n": int(len(a)),
                                       "ml_wins": sorted(a.loc[a.verdict == "ml", "scenario"].tolist()),
                                       "ties": sorted(a.loc[a.verdict == "tie", "scenario"].tolist())}
        cp = pdf[(pdf.rule == ru) & (pdf.target == 0.5) & pdf.scenario.str.startswith("core_")]
        kn["core_paired_0.5"][ru] = cp[["scenario", "best_ml", "diff", "mcse", "verdict"]].round(4).to_dict("records")
        ca = pdf[(pdf.rule == ru) & pdf.scenario.str.startswith("core_")]
        kn["amoc_core_verdicts"][ru] = ca.groupby("target")["verdict"].value_counts().unstack(fill_value=0).to_dict("index")
    burden = core[(core.target == 0.5) & (core.metric == "burden_py")]
    kn["core_burden_0.5"] = {ru: [round(float(burden[burden.rule == ru]["mean"].min()), 3),
                                  round(float(burden[burden.rule == ru]["mean"].max()), 3)] for ru in RULES}
    kn["replicates"] = int(pdf.groupby("scenario")["n"].max().sum() / 1)
    return kn


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fill", action="store_true")
    args = ap.parse_args()
    df = load()
    tdir = OUT / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    core = core_table(df)
    pdf = paired(df)
    core.to_csv(tdir / "core.csv", index=False)
    pdf.to_csv(tdir / "paired.csv", index=False)
    kn = key_numbers(core, pdf)
    kn["replicates_total"] = int(df.groupby("scenario")["rep"].nunique().sum())
    kn["scenarios"] = int(df["scenario"].nunique())
    (tdir / "key_numbers.json").write_text(json.dumps(kn, indent=1, default=str), encoding="utf-8")
    tex = latex_table(core)
    (tdir / "paper_tab_harmonised.tex").write_text(tex, encoding="utf-8")
    if args.fill:
        from paper_assets import fill_blocks, fit_width
        p = ROOT / "paper" / "main.tex"
        p.write_text(fill_blocks(p.read_text(encoding="utf-8"), {"tab_harmonised": fit_width(tex)}), encoding="utf-8")
    print(json.dumps({k: kn[k] for k in ("core_sens_0.5", "core_burden_0.5", "replicates_total", "scenarios")}, indent=1))
    for ru in RULES:
        v = kn["arms_verdicts_0.5"][ru]
        print(ru, {k: v[k] for k in v if k not in ("ml_wins", "ties")}, "ML:", v["ml_wins"], "tie:", v["ties"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
