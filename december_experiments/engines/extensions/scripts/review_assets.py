#!/usr/bin/env python
"""LaTeX tables for the review run (DECISIONS D14), from results/review/tables (scripts/review_report.py).

    python scripts/review_assets.py            # results/review/tables/paper_*.tex
    python scripts/review_assets.py --fill     # also fills the %<<...>> blocks in paper/main.tex
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
TAB = ROOT / "results" / "review" / "tables"
KS = [5, 10, 20, 40]
ARM_KS = [5, 20, 40]
LAB = {"cusum": "CUSUM", "rcv": "RCV rule", "lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid", "calendar": "Calendar"}
DET_LAB = {"lr": "LR", "lgbm": "LightGBM", "hyb": "Hybrid"}
ARMS = [("core", "Core (stable baseline)"), ("ar", "Autocorrelated noise"), ("heavytail", "Heavy-tailed noise"),
        ("recovery", "Recovering graft"), ("drift015", "Faster drift"), ("triggered", "Creatinine-triggered diagnosis"),
        ("adverse", "All five together"), ("timing50", "Steeper event timing"), ("timingflat", "Flat event timing")]
D14 = [f"{l}_d14{s}" for l in ("lr", "lgbm", "hyb") for s in ("", "_nc")]
PROD = [f"{l}_prod{s}" for l in ("lr", "lgbm", "hyb") for s in ("", "_nc")]


def det_label(m: str) -> str:
    l, rest = m.split("_", 1)
    return DET_LAB[l] + (", no time" if rest.endswith("_nc") else "")


def f2(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.2f}"


def load():
    mon = pd.read_csv(TAB / "monitoring_summary.csv")
    paired = pd.read_csv(TAB / "monitoring_paired.csv")
    lm = pd.read_csv(TAB / "landmark_errors.csv")
    rk = pd.read_csv(TAB / "ranking_ts.csv")
    dv = pd.read_csv(TAB / "detector_validation.csv")
    return mon, paired, lm, rk, dv


def sens(mon, sc, m, strat="mon_true", col="mean"):
    x = mon[(mon.scenario == sc) & (mon.method == m) & (mon.strategy == strat) & (mon.metric == "sens")]
    return float(x[col].iloc[0]) if len(x) else np.nan


def tab_detectors(mon) -> str:
    rows = [("\\emph{Label-free}", None)]
    rows += [(LAB["cusum"], "cusum")]
    rows += [("\\emph{Landmark prediction models ($H=30$; main analysis)}", None)]
    rows += [(LAB[m], m) for m in ("lr", "lgbm", "hybrid")]
    rows += [("\\emph{Detectors, label: diagnosis within 14 days}", None)]
    rows += [(det_label(m), m) for m in D14]
    rows += [("\\emph{Detectors, label: inside the simulated prodrome (not available in practice)}", None)]
    rows += [(det_label(m), m) for m in PROD]
    lines = []
    for lab, m in rows:
        if m is None:
            lines.append(f"\\multicolumn{{11}}{{@{{}}l}}{{{lab}}} \\\\")
            continue
        cells = [f2(sens(mon, f"core_K{k}", m)) for k in KS]
        cells += [f2(sens(mon, f"core_K{k}", m, "refr30@0.5")) for k in KS]
        cells += [f2(sens(mon, f"nullsignal_K{k}", m)) for k in (20, 40)]
        lines.append(" & ".join(["\\quad " + lab] + cells) + " \\\\")
    sub = mon[(mon.metric == "sens") & mon.strategy.isin(["mon_true", "refr30@0.5"]) & mon.scenario.str.startswith("core_K")]
    mcse = float(sub["mcse"].max())
    cap = ("Supervised detectors against the label-free CUSUM (post hoc; core grid and negative control, "
           "$N=200$). Sensitivity in the prodrome-locked window on the test cohorts at 0.5 alarm episodes per "
           "patient-year, with every threshold calibrated without labels on out-of-fold development scores. "
           "Detectors are trained on every post-baseline draw with a detection label; \\emph{no time}: without "
           "time since transplantation. \\emph{Own rules}: consecutive alarmed draws form one episode (CUSUM: "
           "each reset alarm); \\emph{30-day refractory}: a patient's alarms at most 30 days apart form one "
           f"episode, for every method. No signal: rejections without any creatinine rise. MCSE $\\leq {mcse:.3f}$.")
    return "\n".join([
        "\\begin{tableorg}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:detectors}}",
        "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{@{}lrrrrrrrrrr@{}}", "\\toprule",
        " & \\multicolumn{4}{c}{Own episode rules} & \\multicolumn{4}{c}{30-day refractory rule} & "
        "\\multicolumn{2}{c}{No signal} \\\\",
        "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-11}",
        "Method & $K=5$ & 10 & 20 & 40 & $K=5$ & 10 & 20 & 40 & $K=20$ & 40 \\\\", "\\midrule",
        *lines, "\\botrule", "\\end{tabular}}", "\\end{tableorg}"])


def best_of(mon, sc, methods, strat="mon_true"):
    x = mon[(mon.scenario == sc) & mon.method.isin(methods) & (mon.strategy == strat) & (mon.metric == "sens")]
    if not len(x):
        return None, np.nan
    r = x.loc[x["mean"].idxmax()]
    return r["method"], float(r["mean"])


def pdiff(paired, sc, m, strat="mon_true"):
    x = paired[(paired.scenario == sc) & (paired.method == m) & (paired.strategy == strat) & (paired.window == "true")]
    return (float(x.mean_diff.iloc[0]), float(x.mcse.iloc[0])) if len(x) else (np.nan, np.nan)


def tab_arms(mon, paired) -> str:
    lines = []
    for arm, lab in ARMS:
        ks = ARM_KS
        first = True
        for k in ks:
            sc = f"{arm}_K{k}"
            if not len(mon[mon.scenario == sc]):
                continue
            c = sens(mon, sc, "cusum")
            lr = sens(mon, sc, "lr")
            bm, bv = best_of(mon, sc, D14)
            pm, pv = best_of(mon, sc, PROD)
            d, se = pdiff(paired, sc, bm) if bm else (np.nan, np.nan)
            bm_r, _ = best_of(mon, sc, D14, "refr30@0.5")
            dr, ser = pdiff(paired, sc, bm_r, "refr30@0.5") if bm_r else (np.nan, np.nan)
            name = f"\\multirow{{{len(ks)}}}{{*}}{{{lab}}}" if first else ""
            first = False
            lines.append(" & ".join([name, str(k), f2(c), f2(lr), f"{f2(bv)} ({det_label(bm)})" if bm else "--",
                                     f2(pv), f"${d:+.2f}$ ({se:.3f})", f"${dr:+.2f}$ ({ser:.3f})"]) + " \\\\")
        lines.append("\\midrule")
    lines = lines[:-1]
    cap = ("Monitoring under conditions that are harder for CUSUM, and under other event-time distributions "
           "(post hoc; $N=200$; 250 replicates per scenario, core 500--1{,}000). Sensitivity in the prodrome-locked "
           "window at 0.5 alarm episodes per patient-year. LR: the landmark prediction model of the main analysis. "
           "Best detector: the 14-day-label detector (of six) with the highest mean sensitivity in that scenario, "
           "chosen after the fact; prodrome label: the best of six detectors trained on the simulated prodrome. "
           "Difference: CUSUM minus the best 14-day detector, paired by replicate (MCSE), under each method's own "
           "episode rules and under the 30-day refractory rule (best detector re-chosen).")
    return "\n".join([
        "\\begin{tableorg}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:adverse}}",
        "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{@{}llrrlrrr@{}}", "\\toprule",
        " & & & & \\multicolumn{2}{c}{Detectors} & \\multicolumn{2}{c}{CUSUM minus best 14-day detector} \\\\",
        "\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
        "Scenario & $K$ & CUSUM & LR & Best, 14-day label & Prodrome label & Own rules & 30-day refractory \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}}", "\\end{tableorg}"])


def lmv(lm, sc, m, metric, strat, col):
    x = lm[(lm.scenario == sc) & (lm.method == m) & (lm.metric == metric) & (lm.strategy == strat)]
    return float(x[col].iloc[0]) if len(x) else np.nan


def tab_ts(lm, rk) -> str:
    lines = []
    for k in KS:
        sc = f"core_K{k}"
        tv = [f2(lmv(lm, sc, m, "auroc_ts", "true", "mean_true")) for m in ("lr", "lgbm", "hybrid", "cusum", "rcv")]
        b = [f"${lmv(lm, sc, 'lr', 'auroc_ts', s, 'bias'):+.3f}$" for s in ("apparent", "cv", "cv_fold")]
        sd = f"{lmv(lm, sc, 'lr', 'auroc_ts', 'cv', 'sd_err'):.2f}"
        cal_cv = f"{lmv(lm, sc, 'calendar', 'auroc_ts', 'cv', 'mean_est'):.2f}"
        r = rk[(rk.scenario == sc)].set_index("metric")
        pc = [f"{r.loc[mm, 'p_correct']:.2f}" if mm in r.index else "--" for mm in ("auroc", "auroc_ts")]
        lines.append(" & ".join([str(k)] + tv + b + [sd, cal_cv] + pc) + " \\\\")
    cap = ("Time-stratified AUROC (post hoc; core grid, $H=30$ days): concordance between positive and negative "
           "landmark instances from the same landmark day, so that time since transplantation cannot contribute "
           "(the calendar model scores exactly 0.5 on the truth). True: mean over replicates for the final models. "
           "LR: mean optimism of the apparent, pooled-CV and fold-mean CV estimates, and replicate SD of the "
           "pooled-CV error. Calendar, pooled CV: its mean pooled-CV estimate (truth 0.5). P(correct): probability "
           "that CV picks the truly best method: pooled CV on the pooled AUROC, and the mean of fold-wise CV "
           "estimates on the stratified AUROC, which pooled CV cannot estimate (five methods without the calendar "
           "model for the latter).")
    return "\n".join([
        "\\begin{tableorg}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:tsauroc}}",
        "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{@{}rrrrrrrrrrrrr@{}}", "\\toprule",
        " & \\multicolumn{5}{c}{True stratified AUROC} & \\multicolumn{4}{c}{LR: optimism and SD} & "
        "Calendar & \\multicolumn{2}{c}{P(correct)} \\\\",
        "\\cmidrule(lr){2-6}\\cmidrule(lr){7-10}\\cmidrule(lr){12-13}",
        "$K$ & LR & LightGBM & Hybrid & CUSUM & RCV & Apparent & CV & Fold-mean & SD & pooled CV & Pooled & "
        "Stratified \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}}", "\\end{tableorg}"])


def tab_timing(lm) -> str:
    lines = []
    for arm, lab in (("timing50", "Steeper (scale 50\\,d)"), ("core", "Default (scale 100\\,d)"),
                     ("timingflat", "Flat (uniform)")):
        first = True
        ks = ARM_KS if arm != "core" else [5, 20, 40]
        for k in ks:
            sc = f"{arm}_K{k}"
            if not len(lm[lm.scenario == sc]):
                continue
            tv = [f2(lmv(lm, sc, m, "auroc", "true", "mean_true")) for m in ("calendar", "lr", "lgbm", "hybrid", "cusum")]
            ts = [f2(lmv(lm, sc, m, "auroc_ts", "true", "mean_true")) for m in ("lr", "cusum")]
            opt = [f"${lmv(lm, sc, 'lr', 'auroc', s, 'bias'):+.2f}$" for s in ("apparent", "cv")]
            sd = f2(lmv(lm, sc, "lr", "auroc", "cv", "sd_err"))
            name = f"\\multirow{{{len(ks)}}}{{*}}{{{lab}}}" if first else ""
            first = False
            lines.append(" & ".join([name, str(k)] + tv + ts + opt + [sd]) + " \\\\")
        lines.append("\\midrule")
    lines = lines[:-1]
    cap = ("Landmark discrimination and validation under other event-time distributions (post hoc; $N=200$, "
           "$H=30$ days). True pooled and time-stratified AUROC of the final models (means over replicates), and "
           "for LR the mean optimism of the apparent and pooled-CV estimates and the replicate SD of the CV error.")
    return "\n".join([
        "\\begin{tableorg}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:timing}}",
        "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{@{}llrrrrrrrrrr@{}}", "\\toprule",
        " & & \\multicolumn{5}{c}{True AUROC} & \\multicolumn{2}{c}{True stratified} & "
        "\\multicolumn{3}{c}{LR validation} \\\\",
        "\\cmidrule(lr){3-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-12}",
        "Event timing & $K$ & Calendar & LR & LightGBM & Hybrid & CUSUM & LR & CUSUM & Apparent & CV & SD \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}}", "\\end{tableorg}"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fill", action="store_true")
    args = ap.parse_args()
    mon, paired, lm, rk, dv = load()
    blocks = {"tab_detectors": tab_detectors(mon), "tab_adverse": tab_arms(mon, paired),
              "tab_tsauroc": tab_ts(lm, rk), "tab_timing": tab_timing(lm)}
    for k, v in blocks.items():
        (TAB / f"paper_{k}.tex").write_text(v, encoding="utf-8")
    if args.fill:
        from paper_assets import fill_blocks
        p = ROOT / "paper" / "main.tex"
        p.write_text(fill_blocks(p.read_text(encoding="utf-8"), blocks), encoding="utf-8")
    for v in blocks.values():
        print(v, "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
