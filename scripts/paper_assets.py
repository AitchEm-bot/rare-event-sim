#!/usr/bin/env python
"""Build the paper's tables, figures and key numbers from a finished run.

    python scripts/paper_assets.py --run results/full

* writes paper/figures/*.pdf (copied from <run>/figures)
* writes <run>/tables/key_numbers.json (every number quoted in RESULTS.md / the paper)
* fills the blocks  %<<name>> ... %<</name>>  in paper/main.tex with generated LaTeX tables
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import report as R      # noqa: E402

KS = [5, 10, 20, 40]
LAB = {"calendar": "Calendar", "lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid", "cusum": "CUSUM",
       "rcv": "RCV rule"}


def f3(x, sign=False):
    if x is None or not np.isfinite(x):
        return "--"
    return f"{x:+.3f}" if sign else f"{x:.3f}"


def f2(x, sign=False):
    if x is None or not np.isfinite(x):
        return "--"
    return f"{x:+.2f}" if sign else f"{x:.2f}"


def one(df, **kw):
    d = R.pick(df, **kw)
    return d.iloc[0] if len(d) else None


def val(row, col):
    return float(row[col]) if row is not None and col in row and pd.notna(row[col]) else float("nan")


# --------------------------------------------------------------------------- key numbers
def key_numbers(S, util: dict | None) -> dict:
    est, tru, rk, meta = S["estimates"], S["truth"], S["ranking"], S["meta"]
    out = {"replicates": S["reps"], "core": {}, "monitoring": {}, "ranking": {}, "oracle": {}, "arms": {},
           "utility": util or {}}
    for k in KS:
        sc = f"core_K{k}"
        if sc in meta:
            out["oracle"][sc] = meta[sc].get("oracle")
        for H in (14, 30, 60):
            for m in LAB:
                t = one(tru, scenario=sc, horizon=H, method=m, metric="auroc", strategy="true")
                if t is None:
                    continue
                rec = {"true_mean": val(t, "mean"), "true_sd": val(t, "sd"), "true_mcse": val(t, "mcse_mean")}
                for metric in ("auroc", "auprc"):
                    tt = one(tru, scenario=sc, horizon=H, method=m, metric=metric, strategy="true")
                    rec[f"true_{metric}"] = val(tt, "mean")
                    for st in ("apparent", "split", "cv", "cv_fold", "rcv", "boot"):
                        e = one(est, scenario=sc, horizon=H, method=m, metric=metric, strategy=st)
                        if e is None:
                            continue
                        rec[f"{metric}_{st}"] = {
                            "mean_est": val(e, "mean_est"), "bias": val(e, "bias"), "mcse": val(e, "mcse_bias"),
                            "sd_est": val(e, "sd_est"), "rmse": val(e, "rmse"), "coverage": val(e, "coverage"),
                            "mcse_cov": val(e, "mcse_cov"), "width": val(e, "width"), "bias_alt": val(e, "bias_alt"),
                            "cov_alt": val(e, "cov_alt"), "sd_err": val(e, "sd_err"), "n": val(e, "n"),
                            "undefined_rate": val(e, "undefined_rate")}
                for metric in ("slope", "citl", "sbrier", "brier", "oe"):
                    tt = one(tru, scenario=sc, horizon=H, method=m, metric=metric, strategy="true")
                    if tt is not None:
                        rec[f"true_{metric}_median"] = val(tt, "median")
                        rec[f"true_{metric}_q25"] = val(tt, "q250")
                        rec[f"true_{metric}_q75"] = val(tt, "q750")
                        for st in ("apparent", "cv", "boot", "split"):
                            e = one(est, scenario=sc, horizon=H, method=m, metric=metric, strategy=st)
                            if e is not None:
                                rec[f"{metric}_{st}_median_est"] = val(e, "med_est")
                                rec[f"{metric}_{st}_median_err"] = val(e, "med_err")
                out["core"][f"{sc}_h{H}_{m}"] = rec
        for m in LAB:
            if m == "calendar":
                continue
            rec = {}
            for metric in ("sens", "fa_py", "lead", "burden_py"):
                t = one(tru, scenario=sc, method=m, metric=metric, strategy="mon_true")
                if t is None:
                    continue
                rec[f"test_{metric}_true"] = val(t, "mean")
                rec[f"test_{metric}_study"] = val(t, "mean_alt")
                rec[f"test_{metric}_true_median"] = val(t, "median")
                rec[f"test_{metric}_study_median"] = val(t, "median_alt")
                for st in ("mon_cv", "mon_apparent"):
                    e = one(est, scenario=sc, method=m, metric=metric, strategy=st)
                    if e is not None:
                        rec[f"{st}_{metric}_mean"] = val(e, "mean_est")
                        rec[f"{st}_{metric}_median"] = val(e, "med_est")
                        rec[f"{st}_{metric}_bias_vs_true"] = val(e, "bias")
                        rec[f"{st}_{metric}_bias_vs_study"] = val(e, "bias_alt")
            amoc = {}
            for tgt in ("0.1", "0.25", "0.5", "1", "2", "4"):
                row = {}
                for metric in ("sens", "fa_py", "lead", "burden_py"):
                    t = one(tru, scenario=sc, method=m, metric=metric, strategy=f"amoc@{tgt}")
                    if t is not None:
                        row[metric] = val(t, "mean")
                        row[f"{metric}_study"] = val(t, "mean_alt")
                        row[f"{metric}_median"] = val(t, "median")
                amoc[tgt] = row
            rec["amoc"] = amoc
            out["monitoring"][f"{sc}_{m}"] = rec
        if not rk.empty:
            r = rk[(rk["scenario"] == sc)]
            for _, x in r.iterrows():
                out["ranking"][f"{sc}_h{int(x['horizon'])}"] = {c: (float(x[c]) if isinstance(x[c], (int, float, np.floating)) else x[c])
                                                                for c in r.columns if c not in ("scenario",)}
    # arms: H = 30
    for sc, m_ in meta.items():
        blk = m_["scenario"].get("block")
        rec = {"block": blk, "oracle_auroc_h30": (m_.get("oracle") or {}).get("oracle_auroc_h30")}
        for m in LAB:
            t = one(tru, scenario=sc, horizon=30, method=m, metric="auroc", strategy="true")
            e = one(est, scenario=sc, horizon=30, method=m, metric="auroc", strategy="cv")
            a = one(est, scenario=sc, horizon=30, method=m, metric="auroc", strategy="apparent")
            if t is not None:
                rec[m] = {"true": val(t, "mean"), "true_sd": val(t, "sd"), "cv_bias": val(e, "bias"),
                          "cv_mcse": val(e, "mcse_bias"), "app_bias": val(a, "bias"), "cv_sd": val(e, "sd_est")}
            s = one(tru, scenario=sc, method=m, metric="sens", strategy="mon_true")
            if s is not None:
                rec.setdefault(m, {})["sens_true"] = val(s, "mean")
                rec[m]["sens_study"] = val(s, "mean_alt")
                ld = one(tru, scenario=sc, method=m, metric="lead", strategy="mon_true")
                rec[m]["lead_true"] = val(ld, "mean")
                fa = one(tru, scenario=sc, method=m, metric="fa_py", strategy="mon_true")
                rec[m]["fa_py"] = val(fa, "mean")
        out["arms"][sc] = rec
    mc = R.mcse_summary(S)
    out["mcse"] = mc.to_dict(orient="records") if not mc.empty else []
    out["fidelity"] = {k: v.get("fidelity") for k, v in meta.items()}
    return out


# --------------------------------------------------------------------------- LaTeX tables
def tab_core(S, metric="auroc", horizon=30) -> str:
    est, tru = S["estimates"], S["truth"]
    strategies = ["apparent", "split", "cv", "cv_fold", "rcv", "boot"]
    head = ("$K$ & Method & True & Apparent & Split & CV pooled & CV fold-mean & Repeated CV & Bootstrap \\\\")
    lines = []
    for k in KS:
        sc = f"core_K{k}"
        rows = []
        for m in LAB:
            t = one(tru, scenario=sc, horizon=horizon, method=m, metric=metric, strategy="true")
            if t is None:
                continue
            cells = [LAB[m], f"{val(t, 'mean'):.3f} ({val(t, 'sd'):.3f})"]
            for st in strategies:
                e = one(est, scenario=sc, horizon=horizon, method=m, metric=metric, strategy=st)
                cells.append("--" if e is None else f"{val(e, 'bias'):+.3f}")
            rows.append(cells)
        if not rows:
            continue
        for i, cells in enumerate(rows):
            lead = f"\\multirow{{{len(rows)}}}{{*}}{{{k}}}" if i == 0 else ""
            lines.append(" & ".join([lead] + cells) + " \\\\")
        lines.append("\\midrule")
    if lines and lines[-1] == "\\midrule":
        lines = lines[:-1]
    mc = R.pick(est, horizon=horizon, metric=metric)
    mc = mc[mc["scenario"].str.startswith("core_K") & mc["strategy"].isin(strategies)]
    mcse_max = float(mc["mcse_bias"].max()) if len(mc) else float("nan")
    what = "AUROC" if metric == "auroc" else "AUPRC"
    cap = (f"Optimism of internal validation for {what} (core grid, $N=200$, $H={horizon}$ days). "
           f"\\emph{{True}}: mean (SD) over replicates of the final model's {what} on the independent test cohort. "
           f"Other columns: mean optimism, estimate minus true (largest Monte Carlo SE {mcse_max:.3f}). "
           "Repeated CV was run for calendar, LR, CUSUM and hybrid; the optimism bootstrap for calendar and LR. "
           "CUSUM and the RCV rule have no parameters fitted to the outcome, so their apparent and true values agree "
           "in expectation.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:core-{metric}}}",
        "\\begin{tabular}{@{}cllrrrrrr@{}}", "\\toprule", head, "\\midrule", *lines, "\\botrule",
        "\\end{tabular}", "\\end{table}"])


def tab_coverage(S, horizon=30) -> str:
    est = S["estimates"]
    lines = []
    for k in KS:
        sc = f"core_K{k}"
        rows = []
        for m in LAB:
            cells = [LAB[m]]
            ok = False
            for st in ("split", "cv", "cv_fold"):
                e = one(est, scenario=sc, horizon=horizon, method=m, metric="auroc", strategy=st)
                if e is None:
                    cells += ["--", "--"]
                    continue
                ok = True
                cells += [f"{100 * val(e, 'coverage'):.0f}", f"{val(e, 'width'):.2f}"]
            e = one(est, scenario=sc, horizon=horizon, method=m, metric="auroc", strategy="split")
            cells.append("--" if e is None or not np.isfinite(val(e, "cov_alt")) else f"{100 * val(e, 'cov_alt'):.0f}")
            if ok:
                rows.append(cells)
        for i, cells in enumerate(rows):
            lead = f"\\multirow{{{len(rows)}}}{{*}}{{{k}}}" if i == 0 else ""
            lines.append(" & ".join([lead] + cells) + " \\\\")
        lines.append("\\midrule")
    if lines and lines[-1] == "\\midrule":
        lines = lines[:-1]
    cap = ("Coverage (\\%) of the final model's true AUROC by nominal 95\\% intervals, and mean interval width "
           f"(core grid, $H={horizon}$ days). Split: patient-cluster bootstrap on the 30\\% test part; CV pooled: "
           "cluster bootstrap of pooled out-of-fold predictions; CV fold-mean: $t$ interval of the five fold estimates. "
           "Last column: coverage of the split model's own true AUROC. MCSE of a coverage near 95\\% is about "
           "1 percentage point.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:coverage}}",
        "\\begin{tabular}{@{}clrrrrrrr@{}}", "\\toprule",
        " & & \\multicolumn{2}{c}{Split} & \\multicolumn{2}{c}{CV pooled} & \\multicolumn{2}{c}{CV fold-mean} & Split \\\\",
        "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
        "$K$ & Method & Cov. & Width & Cov. & Width & Cov. & Width & own model \\\\", "\\midrule",
        *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


def tab_monitoring(S) -> str:
    est, tru = S["estimates"], S["truth"]
    # alarmed draws per patient-year: computed by the review run on the same core replicates
    # (scripts/revision2_assets.py -> results/revision2/alarm_draws_core.csv); "--" if absent
    ad_path = ROOT / "results" / "revision2" / "alarm_draws_core.csv"
    ad = (pd.read_csv(ad_path).set_index(["scenario", "method"])["alarm_draws_py"] if ad_path.exists() else pd.Series(dtype=float))
    lines = []
    for k in KS:
        sc = f"core_K{k}"
        rows = []
        for m in ["lr", "lgbm", "hybrid", "cusum", "rcv"]:
            g = lambda metric: one(tru, scenario=sc, method=m, metric=metric, strategy="mon_true")
            s, fa, ld, bd = g("sens"), g("fa_py"), g("lead"), g("burden_py")
            if s is None:
                continue
            ce = one(est, scenario=sc, method=m, metric="sens", strategy="mon_cv")
            ae = one(est, scenario=sc, method=m, metric="sens", strategy="mon_apparent")
            dr = ad.get((sc, m), np.nan)
            rows.append([LAB[m], f"{val(bd, 'mean'):.2f}", f"{val(fa, 'mean'):.2f}",
                         f"{dr:.2f}" if pd.notna(dr) else "--",
                         f"{val(s, 'mean'):.2f}", f"{val(s, 'mean_alt'):.2f}",
                         f"{val(ae, 'mean_est'):.2f}" if ae is not None else "--",
                         f"{val(ce, 'mean_est'):.2f}" if ce is not None else "--",
                         f"{val(ld, 'median'):.0f}", f"{val(ld, 'median_alt'):.0f}"])
        for i, cells in enumerate(rows):
            lead = f"\\multirow{{{len(rows)}}}{{*}}{{{k}}}" if i == 0 else ""
            lines.append(" & ".join([lead] + cells) + " \\\\")
        lines.append("\\midrule")
    if lines and lines[-1] == "\\midrule":
        lines = lines[:-1]
    cap = ("Monitoring at a matched alarm burden (thresholds calibrated without labels to 0.5 episodes per "
           "patient-year on development data; core grid). Test: final method on the independent test cohort. "
           "Sensitivity is the share of events with any alarmed draw in the prodrome-locked \\emph{true} window "
           "$[E-L_i-7,E-1]$ or the \\emph{study} window $[E-30,E-1]$. Burden and false alarms count alarm episodes; "
           "alarmed draws count every draw above threshold, so a long run of alarms is one episode but many draws. "
           "Apparent and CV columns are internal "
           "estimates of study-window sensitivity. Lead: median over replicates of the median lead time (days). "
           "The RCV rule uses its fixed clinical threshold, so its burden is not matched. MCSE of the mean "
           "sensitivities $\\leq 0.007$, of burden and false alarms $\\leq 0.02$.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:monitoring}}",
        "\\begin{tabular}{@{}clrrrrrrrrr@{}}", "\\toprule",
        " & & \\multicolumn{3}{c}{Test, per patient-year} & \\multicolumn{2}{c}{Test sensitivity} & "
        "\\multicolumn{2}{c}{Internal sensitivity} & \\multicolumn{2}{c}{Test lead (d)} \\\\",
        "\\cmidrule(lr){3-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}",
        "$K$ & Method & Burden & False alarms & Alarmed draws & True win. & Study win. & Apparent & CV & True win. & Study win. \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


def tab_ranking(S, horizon=30) -> str:
    rk = S["ranking"]
    rk = rk[rk["scenario"].str.startswith("core_K") & (rk["horizon"] == horizon)].copy()
    rk["K"] = rk["scenario"].map(R.k_of)
    # selection by fold-mean CV and the split sample, and a fixed calendar choice (core grid, H = 30):
    # scripts/revision2_assets.py -> results/revision2/selection_by_strategy.csv; "--" if absent
    sp = ROOT / "results" / "revision2" / "selection_by_strategy.csv"
    sel = pd.read_csv(sp).set_index("K") if (sp.exists() and horizon == 30) else pd.DataFrame()
    g = lambda k, c, fmt: (format(sel.loc[k, c], fmt) if k in sel.index else "--")
    lines = []
    for _, x in rk.sort_values("K").iterrows():
        k = int(x["K"])
        best_cols = [c for c in rk.columns if c.startswith("best_")]
        sel_cols = [c for c in rk.columns if c.startswith("sel_")]
        top = max(best_cols, key=lambda c: (x[c] if pd.notna(x[c]) else -1))
        topsel = max(sel_cols, key=lambda c: (x[c] if pd.notna(x[c]) else -1))
        lines.append(" & ".join([
            str(k), f"{x['p_correct']:.2f}", g(k, "p_correct_fold", ".2f"), g(k, "p_correct_split", ".2f"),
            f"{x['regret']:.3f}", g(k, "regret_fold", ".3f"), g(k, "regret_calendar", ".3f"), f"{x['tau']:.2f}",
            f"{x.get('flip_lgbm_vs_lr', np.nan):.2f}", f"{x.get('flip_lr_vs_calendar', np.nan):.2f}",
            f"{LAB.get(top[5:], top[5:])} ({x[top]:.2f})", f"{LAB.get(topsel[4:], topsel[4:])} ({x[topsel]:.2f})"])
            + " \\\\")
    cap = ("Stability of method selection (AUROC, $H=30$ days, core grid). P(correct): probability that "
           "the method with the highest estimated AUROC (pooled out-of-fold CV predictions, the mean of the five "
           "fold-wise CV estimates, or the 70/30 split) is the method with the highest true AUROC in that replicate; "
           "regret: loss in true AUROC from that choice. Always calendar: regret of choosing the calendar model "
           "whatever the data, a default a study could declare in advance but whose merit here is known only in "
           "hindsight. $\\tau$, reversals and the last two columns refer to pooled CV: $\\tau$ is Kendall's rank "
           "correlation of CV and true orderings of the six methods; reversal is the probability that CV orders the "
           "pair wrongly.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:ranking}}",
        "\\begin{tabular}{@{}crrrrrrrrrll@{}}", "\\toprule",
        " & \\multicolumn{3}{c}{P(correct)} & \\multicolumn{3}{c}{Regret} & & \\multicolumn{2}{c}{Reversal} & & \\\\",
        "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){9-10}",
        "$K$ & Pooled CV & Fold-mean CV & Split & Pooled CV & Fold-mean CV & Always calendar & $\\tau$ & "
        "LightGBM vs LR & LR vs calendar & Most often truly best & Most often chosen by CV \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


FID = [
    ("F1_resid_sd", "Within-patient SD of log creatinine", "0.05--0.10", 3),
    ("F1_sigma_hat_robust", "Robust estimate $\\hat\\sigma$ (successive differences)", "$\\approx\\sigma_w$", 3),
    ("F2_draws_per_nonevent_patient", "Draws per non-event patient, days 30--365", "$\\approx 23\\times(1-m)$", 1),
    ("F3_baseline_egfr_median", "Median eGFR at baseline (mL/min/1.73\\,m$^2$)", "plausible (flag only)", 1),
    ("F4_observed_trough_cv_median", "Median observed tacrolimus CV ($\\geq 3$ troughs)", "IPV classes \\cite{benning2026}", 3),
    ("F5_prevalence_weighted", "Event prevalence", "$K/N$", 3),
    ("F6_event_day_median", "Median event day", "early \\cite{lee2026}", 0),
    ("F6_share_events_by_day180", "Share of events by day 180", "majority", 2),
    ("F7_observed_ratio_last_predx_median", "Median last pre-diagnosis ratio to baseline", "assumption-driven", 2),
    ("F7_share_ratio_ge_1.2", "Share of events with last ratio $\\geq 1.2$", "(reported)", 2),
    ("F8_nonevent_any_draw_ge_1.2x_baseline", "Non-event patients with any value $\\geq 1.2\\times$ baseline", "0.2--0.4 (flag)", 2),
    ("F9_egfr_recompute_max_abs_diff", "eGFR recomputation, max.\\ abs.\\ difference", "0", 1),
]


def tab_fidelity(meta, scen=("core_K10", "noise010_K20", "missing030_K20", "freqsparse_K20", "excursion08_K20")) -> str:
    scen = [s for s in scen if s in meta]
    lines = []
    for key, desc, target, nd in FID:
        cells = [desc, target]
        for s in scen:
            v = (meta[s].get("fidelity") or {}).get(key)
            cells.append("--" if v is None else (f"{v:.{nd}f}" if nd > 0 else f"{v:.0f}"))
        lines.append(" & ".join(cells) + " \\\\")
    names = {"core_K10": "Default", "noise010_K20": "$\\sigma_w$ 0.10", "missing030_K20": "30\\% missing",
             "freqsparse_K20": "Sparse", "excursion08_K20": "Excursions 0.8"}
    cap = ("Fidelity diagnostics of the synthetic test cohorts (each 50{,}000 patients, sub-sampled and "
           "weighted) against literature targets. $m$ is the missing-draw rate.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:fidelity}}",
        "\\begin{tabular}{@{}p{0.34\\textwidth}l" + "r" * len(scen) + "@{}}", "\\toprule",
        "Quantity & Target & " + " & ".join(names.get(s, s) for s in scen) + " \\\\", "\\midrule",
        *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


def tab_utility(util: dict) -> str:
    if not util:
        return "% utility checks not available"
    rows = []
    u3 = util.get("U3_sigma_recovery", {})
    for sw, r in u3.items():
        rows.append(f"U3 & $\\hat\\sigma$ recovers $\\sigma_w={float(sw):.2f}$ & mean {r['mean']:.4f} "
                    f"(relative bias {100 * r['rel_bias']:+.1f}\\%) \\\\")
    u2b = util.get("U2b_cusum_burden")
    if u2b:
        rows.append(f"U2 & CUSUM alarm burden on new data (target 0.5/patient-year) & {u2b['mean']:.3f} "
                    f"(SD {u2b['sd']:.3f}) \\\\")
    u2 = util.get("U2_permutation_null", {})
    for k, d in u2.items():
        parts = [f"{LAB[m]} {d[m]['test']['mean']:.2f} / {d[m]['apparent']['mean']:.2f} / {d[m]['cv']['mean']:.2f}"
                 for m in ("lr", "lgbm") if m in d]
        rows.append(f"U2 & Permuted labels, $K={k[1:]}$: test / apparent / CV AUROC & " + "; ".join(parts) + " \\\\")
    u1 = util.get("U1_learnability", {})
    if u1:
        orc = u1.get("oracle", {})
        parts = [f"{LAB[m]} {u1[m]['h30']['auroc']:.3f}" for m in ("calendar", "lr", "lgbm", "hybrid", "cusum")
                 if m in u1]
        rows.append("U1 & $N=20{,}000$ (1{,}000 events), test AUROC at $H=30$ & " + "; ".join(parts)
                    + f"; oracle {orc.get('h30', float('nan')):.3f} \\\\")
    cap = ("Utility checks: parameter recovery (U3), known answers (U2) and learnability (U1). For U2 the "
           "supervised models were trained on development cohorts with permuted landmark labels.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:utility}}",
        "\\begin{tabular}{@{}lp{0.42\\textwidth}p{0.42\\textwidth}@{}}", "\\toprule",
        "Check & Quantity & Result \\\\", "\\midrule", *rows, "\\botrule", "\\end{tabular}", "\\end{table}"])


def tab_accuracy(S, horizon=30) -> str:
    """Brier score, scaled Brier score and calibration-in-the-large (probabilistic methods)."""
    est, tru = S["estimates"], S["truth"]
    lines = []
    for k in KS:
        sc = f"core_K{k}"
        rows = []
        for m in ("calendar", "lr", "lgbm", "hybrid"):
            g = lambda metric: one(tru, scenario=sc, horizon=horizon, method=m, metric=metric, strategy="true")
            b, sb, ci, oe = g("brier"), g("sbrier"), g("citl"), g("oe")
            if b is None:
                continue
            cells = [LAB[m], f"{1000 * val(b, 'mean'):.2f}", f"{val(sb, 'mean'):+.3f} ({val(sb, 'sd'):.3f})"]
            for st in ("apparent", "cv", "boot"):
                x = one(est, scenario=sc, horizon=horizon, method=m, metric="sbrier", strategy=st)
                cells.append("--" if x is None else f"{val(x, 'bias'):+.3f}")
            cells.append(f"{val(ci, 'median'):+.2f} [{val(ci, 'q250'):+.2f}, {val(ci, 'q750'):+.2f}]")
            cells.append(f"{val(oe, 'median'):.2f}")
            for st in ("apparent", "cv", "split"):
                x = one(est, scenario=sc, horizon=horizon, method=m, metric="citl", strategy=st)
                cells.append("--" if x is None else f"{val(x, 'med_est'):+.2f}")
            rows.append([re.sub(r"[+-](0\.0+)(?!\d*[1-9])", r"\1", c) for c in cells])   # no signed zeros
        for i, cells in enumerate(rows):
            lead = f"\\multirow{{{len(rows)}}}{{*}}{{{k}}}" if i == 0 else ""
            lines.append(" & ".join([lead] + cells) + " \\\\")
        lines.append("\\midrule")
    if lines and lines[-1] == "\\midrule":
        lines = lines[:-1]
    cap = ("Overall accuracy and calibration-in-the-large of the probabilistic methods (core grid, $N=200$, "
           f"$H={horizon}$ days). True values are those of the final model on the test cohort. Brier score: mean "
           "($\\times 10^{3}$); scaled Brier score: mean (SD) over replicates and mean optimism of its internal "
           "estimates; calibration-in-the-large (CITL, positive = under-prediction) and observed/expected ratio "
           "(O/E): median [IQR] over replicates, and median internal estimate. Apparent CITL is zero by construction "
           "for logistic models. The optimism bootstrap was run for calendar and LR only.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:accuracy}}",
        "\\begin{tabular}{@{}cl rr rrr lr rrr@{}}", "\\toprule",
        " & & \\multicolumn{5}{c}{Brier score} & \\multicolumn{5}{c}{Calibration-in-the-large} \\\\",
        "\\cmidrule(lr){3-7}\\cmidrule(lr){8-12}",
        " & & True & True scaled & \\multicolumn{3}{c}{Scaled: optimism} & True CITL & True & "
        "\\multicolumn{3}{c}{CITL: internal estimate} \\\\",
        "\\cmidrule(lr){5-7}\\cmidrule(lr){10-12}",
        "$K$ & Method & ($\\times 10^{3}$) & mean (SD) & Apparent & CV pooled & Bootstrap & median [IQR] & O/E & "
        "Apparent & CV pooled & Split \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


ARM_LABEL = {
    "core": "Core (reference)", "oat_prodrome": "Prodrome length", "oat_signal": "Signal strength",
    "oat_noise": "Noise $\\sigma_w$", "oat_missing": "Missing draws", "oat_frequency": "Draw frequency",
    "n_fixed_events": "Cohort size, fixed $K$", "n_fixed_prevalence": "Cohort size, fixed 5\\%",
    "realism_ipv": "No IPV effect", "realism_excursion": "Excursion rate", "realism_retest": "Re-testing",
    "realism_subclinical": "25\\% subclinical", "bracket_easy": "Easy bracket", "bracket_hard": "Hard bracket",
    "control_null_signal": "Negative control (no rise)",
}
ARM_ORDER = ["core", "oat_prodrome", "oat_signal", "oat_noise", "oat_missing", "oat_frequency",
             "n_fixed_events", "n_fixed_prevalence", "realism_ipv", "realism_excursion", "realism_retest",
             "realism_subclinical", "bracket_easy", "bracket_hard", "control_null_signal"]


def scen_level(name: str, meta: dict) -> str:
    ov = meta[name]["scenario"]
    m = re.match(r"N(\d+)_K(\d+)", name)
    if m:
        return f"$N$={m.group(1)}"
    for key, lab in (("prodrome", "$L$="), ("signal", "$\\Delta$="), ("noise", "$\\sigma_w$="),
                     ("missing", "$m$="), ("excursion", "rate=")):
        if name.startswith(key):
            num = re.match(rf"{key}(\d+)", name).group(1)
            val = {"prodrome": num, "signal": f"0.{num[1:]}", "noise": f"0.{num[1:]}",
                   "missing": f"0.{num[1:]}", "excursion": f"0.{num[1:]}"}[key]
            return lab + val
    if name.startswith("freq"):
        return "sparse" if "sparse" in name else "intensive"
    return "--" if not name.startswith("core") else "default"


def tab_arms(S) -> str:
    est, tru, meta = S["estimates"], S["truth"], S["meta"]
    have = set(tru["scenario"])
    rows = []
    for blk in ARM_ORDER:
        names = sorted([n for n, m in meta.items() if m["scenario"].get("block") == blk and n in have],
                       key=lambda n: (R.k_of(n), n))
        if blk == "core":
            names = [n for n in names if R.k_of(n) in (5, 20)]
        first = True
        for n in names:
            def g(m, st="true", metric="auroc", n=n):
                if st == "true":
                    return one(tru, scenario=n, horizon=30, method=m, metric=metric, strategy=st)
                if st == "mon_true":
                    return one(tru, scenario=n, method=m, metric=metric, strategy=st)
                return one(est, scenario=n, horizon=30, method=m, metric=metric, strategy=st)
            cal, lr, gb, cu = (g(m) for m in ("calendar", "lr", "lgbm", "cusum"))
            app, cv, sp = (g("lr", st) for st in ("apparent", "cv", "split"))
            s_lr, s_cu = g("lr", "mon_true", "sens"), g("cusum", "mon_true", "sens")
            cells = [ARM_LABEL[blk] if first else "", scen_level(n, meta), str(R.k_of(n)),
                     f"{(meta[n].get('oracle') or {}).get('oracle_auroc_h30', float('nan')):.2f}",
                     f"{val(cal, 'mean'):.2f}", f"{val(lr, 'mean'):.2f}", f"{val(gb, 'mean'):.2f}", f"{val(cu, 'mean'):.2f}",
                     f"{val(app, 'bias'):+.2f}", f"{val(cv, 'bias'):+.2f}", f"{val(cv, 'sd_est'):.2f}",
                     f"{100 * val(sp, 'coverage'):.0f}", f"{val(s_lr, 'mean'):.2f}", f"{val(s_cu, 'mean'):.2f}"]
            rows.append(" & ".join(cells) + " \\\\")
            first = False
    cap = ("Sensitivity analyses ($H=30$ days). True AUROC of the final models (oracle = full-information "
           "ceiling); for LR: mean optimism of the apparent and pooled-CV estimates, SD of the CV estimate across "
           "replicates and coverage (\\%) of the split-sample bootstrap interval; monitoring sensitivity in the "
           "prodrome-locked window at 0.5 alarm episodes per patient-year for LR and CUSUM. 250 replicates per "
           "scenario (core: 500--1{,}000).")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:arms}}",
        "\\begin{tabular}{@{}lllrrrrrrrrrrr@{}}", "\\toprule",
        " & & & \\multicolumn{5}{c}{True AUROC} & \\multicolumn{4}{c}{LR internal validation} & "
        "\\multicolumn{2}{c}{Sensitivity} \\\\",
        "\\cmidrule(lr){4-8}\\cmidrule(lr){9-12}\\cmidrule(lr){13-14}",
        "Arm & Level & $K$ & Oracle & Calendar & LR & LightGBM & CUSUM & Apparent & CV & CV SD & Split cov. & LR & CUSUM \\\\",
        "\\midrule", *rows, "\\botrule", "\\end{tabular}", "\\end{table}"])


def fit_width(table: str) -> str:
    """Scale a generated table to the text width (the wide multi-strategy tables overflow otherwise)."""
    if "\\begin{tabular}" not in table or "\\resizebox" in table:
        return table
    # sn-jnl wraps `table` in threeparttable, which cannot contain a resized tabular; the class keeps
    # the original environment as `tableorg`, so scaled tables use that instead.
    return (table.replace("\\begin{table}[htbp]", "\\begin{tableorg}[htbp]", 1)
                 .replace("\\end{table}", "\\end{tableorg}", 1)
                 .replace("\\begin{tabular}", "\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}", 1)
                 .replace("\\end{tabular}", "\\end{tabular}}", 1))


def fill_blocks(tex: str, blocks: dict) -> str:
    for name, content in blocks.items():
        pat = re.compile(rf"(%<<{name}>>\n)(?:.*?\n)?(%<</{name}>>)", re.S)
        if not pat.search(tex):
            print(f"warning: block {name} not found in main.tex")
            continue
        tex = pat.sub(lambda m: m.group(1) + content.rstrip("\n") + "\n" + m.group(2), tex)
    return tex


FIGS = {
    "fig0_examples": "fig_examples",
    "fig1_optimism_vs_events_auroc_h30": "fig_optimism_auroc",
    "fig2_seed_variance_auroc_h30": "fig_seed_variance",
    "fig3_amoc_lead_vs_false_alarms": "fig_amoc",
    "fig4_horizon_sensitivity": "fig_horizon",
    "fig5_ci_coverage_auroc_h30": "fig_coverage",
    "fig6_ranking_stability_h30": "fig_ranking",
    "fig7_arms": "fig_arms",
    "fig8_monitoring_internal_vs_true": "fig_monitoring",
    "fig9_cohort_size": "fig_cohort_size",
    "fig1_optimism_vs_events_auprc_h30": "fig_optimism_auprc",
    "fig1_optimism_vs_events_slope_h30": "fig_optimism_slope",
    "figS_optimism_easy_bracket": "fig_easy",
    "figS_optimism_hard_bracket": "fig_hard",
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", type=Path, default=ROOT / "results" / "full")
    ap.add_argument("--paper", type=Path, default=ROOT / "paper")
    ap.add_argument("--utility", type=Path, default=ROOT / "results" / "utility" / "utility.json")
    ap.add_argument("--no-summarise", action="store_true", help="reuse <run>/tables/summary_*.csv")
    args = ap.parse_args()
    if args.no_summarise:
        tdir = args.run / "tables"
        S = {k: pd.read_csv(tdir / f"summary_{k}.csv") for k in ("estimates", "truth", "ranking", "timing")}
        S["meta"] = R.load_meta(args.run)
        S["reps"] = json.loads((tdir / "report_index.json").read_text())["replicates"]
    else:
        S = R.summarise_run(args.run)
        R.all_figures(S, args.run / "figures")
        R.write_tables(S, args.run / "tables")
    util = json.loads(args.utility.read_text()) if args.utility.exists() else {}
    kn = key_numbers(S, util)
    (args.run / "tables" / "key_numbers.json").write_text(json.dumps(kn, indent=1, default=float), encoding="utf-8")
    fdir = args.paper / "figures"
    fdir.mkdir(parents=True, exist_ok=True)
    for src, dst in FIGS.items():
        p = args.run / "figures" / f"{src}.pdf"
        if p.exists():
            shutil.copyfile(p, fdir / f"{dst}.pdf")
    blocks = {"tab_core_auroc": tab_core(S, "auroc"), "tab_core_auprc": tab_core(S, "auprc"),
              "tab_coverage": tab_coverage(S), "tab_monitoring": tab_monitoring(S), "tab_ranking": tab_ranking(S),
              "tab_fidelity": tab_fidelity(S["meta"]), "tab_utility": tab_utility(util),
              "appendix_arms": tab_arms(S), "tab_accuracy": tab_accuracy(S)}
    blocks = {k: (fit_width(v) if k != "tab_utility" else v) for k, v in blocks.items()}
    tex_path = args.paper / "main.tex"
    if tex_path.exists():  # the manuscript is not part of the public repository
        tex = tex_path.read_text(encoding="utf-8")
        tex_path.write_text(fill_blocks(tex, blocks), encoding="utf-8")
    for name, content in blocks.items():
        (args.run / "tables" / f"paper_{name}.tex").write_text(content, encoding="utf-8")
    print("replicates:", sum(S["reps"].values()), "in", len(S["reps"]), "scenarios")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
