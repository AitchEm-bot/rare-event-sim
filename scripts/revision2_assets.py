"""Second-round revision analyses, from stored outputs only (no simulation).

Follow-up to an internal AI review of 15 Oct 2026 (not in this repository), items R5-R8:
  A. method selection by validation strategy (pooled CV, fold-mean CV, split) and a fixed calendar choice
     (core grid, H = 30, AUROC; results/full/raw)                      -> selection_by_strategy.csv
  B. uncertainty of internal monitoring estimates (pre-specified, PLAN.md section 5): CV estimates of
     sensitivity, false alarms and lead against the final method's study-window test values; exact
     binomial intervals for j/K; ranking stability of the four burden-matched monitors -> monitoring_uncertainty.csv,
     monitor_selection.csv
  C. CUSUM versus the 14-day LR detector under three alarm-episode rules, and signal-attributable sensitivity
     (results/review/raw and results/harmonised/raw, paired by replicate) -> rules_comparison.csv
  D. alarmed draws per patient-year of the main monitors (review run, core) -> alarm_draws_core.csv

Writes results/revision2/*.csv and the LaTeX blocks tab_rules and tab_monuncert; with --fill also fills
%<<tab_rules>> and %<<tab_monuncert>> in paper/main.tex (scripts/paper_assets.py picks up A and D).

    python scripts/revision2_assets.py [--fill]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from paper_assets import fill_blocks, fit_width  # noqa: E402

RES = ROOT / "results"
OUT = RES / "revision2"
KS = (5, 10, 20, 40)
M6 = ["calendar", "lr", "lgbm", "hybrid", "cusum", "rcv"]
MON = ["lr", "lgbm", "hybrid", "cusum"]
MAIN_MON = ["lr", "lgbm", "hybrid", "cusum", "rcv"]
LAB = {"calendar": "Calendar", "lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid", "cusum": "CUSUM", "rcv": "RCV rule"}
COLS = ["rep", "horizon", "method", "strategy", "metric", "value", "true", "true_alt"]


def read_dir(d: Path, keep) -> pd.DataFrame:
    parts = []
    for f in sorted(d.glob("rep_*.parquet")):
        x = pd.read_parquet(f, columns=COLS)
        parts.append(x[keep(x)])
    return pd.concat(parts, ignore_index=True)


def mcse(x) -> float:
    x = np.asarray(x, float)
    return float(x.std(ddof=1) / np.sqrt(len(x)))


# --------------------------------------------------------------------------- A + B. main run, core grid
def main_run_core(k: int) -> pd.DataFrame:
    def keep(x):
        a = (x.horizon == 30) & (x.metric == "auroc") & x.strategy.isin(["true", "cv", "cv_fold", "split"]) & x.method.isin(M6)
        b = x.metric.isin(["sens", "fa_py", "lead"]) & x.strategy.isin(["mon_cv", "mon_true"]) & x.method.isin(MON)
        return a | b
    return read_dir(RES / "full" / "raw" / f"core_K{k}", keep)


def selection(d: pd.DataFrame, k: int) -> dict:
    a = d[d.metric == "auroc"]
    P = a.pivot_table(index=["rep", "strategy"], columns="method", values="value")
    tru = P.xs("true", level="strategy")[M6]
    best = tru.idxmax(axis=1)
    row = {"K": k, "n": len(tru), "share_calendar_best": float((best == "calendar").mean())}
    for s, lab in (("cv", "pooled"), ("cv_fold", "fold"), ("split", "split")):
        est = P.xs(s, level="strategy").reindex(tru.index)[M6]
        ok = est.notna().all(axis=1)
        pick = est[ok].idxmax(axis=1)
        reg = tru.max(axis=1)[ok].to_numpy() - np.array([tru.loc[i, p] for i, p in pick.items()])
        row[f"p_correct_{lab}"] = float((pick == best[ok]).mean())
        row[f"regret_{lab}"] = float(reg.mean())
        row[f"n_{lab}"] = int(ok.sum())
    row["regret_calendar"] = float((tru.max(axis=1) - tru["calendar"]).mean())
    return row


def monitoring_uncertainty(d: pd.DataFrame, k: int, rng) -> tuple[list[dict], dict]:
    rows = []
    s = d[d.metric.isin(["sens", "fa_py", "lead"])]
    piv = {(st, mt, col): s[(s.strategy == st) & (s.metric == mt)].pivot(index="rep", columns="method", values=col)[MON]
           for st in ("mon_cv", "mon_true") for mt in ("sens", "fa_py", "lead") for col in ("value", "true_alt")}
    cv_s, te_s = piv[("mon_cv", "sens", "value")], piv[("mon_true", "sens", "true_alt")]
    for m in MON:
        e, t = cv_s[m], te_s[m]
        j = np.round(e * k).astype(int)
        lo = np.where(j == 0, 0.0, beta.ppf(0.025, j, k - j + 1))
        hi = np.where(j == k, 1.0, beta.ppf(0.975, j + 1, k - j))
        fe, ft = piv[("mon_cv", "fa_py", "value")][m], piv[("mon_true", "fa_py", "true_alt")][m]
        le, lt = piv[("mon_cv", "lead", "value")][m], piv[("mon_true", "lead", "true_alt")][m]
        okl = le.notna() & lt.notna()
        rows.append({
            "K": k, "method": m, "n": len(e),
            "sens_cv_mean": e.mean(), "sens_test_mean": t.mean(), "sens_cv_sd": e.std(), "sens_test_sd": t.std(),
            "sens_bias": (e - t).mean(), "sens_rmse": float(np.sqrt(((e - t) ** 2).mean())),
            "exact_ci_coverage": float(((t >= lo) & (t <= hi)).mean()), "exact_ci_width": float((hi - lo).mean()),
            "fa_cv_mean": fe.mean(), "fa_test_mean": ft.mean(), "fa_cv_sd": fe.std(), "fa_test_sd": ft.std(),
            "fa_rmse": float(np.sqrt(((fe - ft) ** 2).mean())),
            "lead_n": int(okl.sum()), "lead_cv_sd": le[okl].std(), "lead_test_sd": lt[okl].std(),
            "lead_rmse": float(np.sqrt(((le[okl] - lt[okl]) ** 2).mean())),
        })
    # which of the four burden-matched monitors is truly most sensitive, and does CV pick it (ties at random)
    best = te_s.idxmax(axis=1)
    pick = (cv_s + rng.uniform(0, 1e-9, cv_s.shape)).idxmax(axis=1)
    ties = cv_s.eq(cv_s.max(axis=1), axis=0).sum(axis=1) > 1
    regret = np.array([te_s.loc[i].max() - te_s.loc[i, p] for i, p in pick.items()])
    sel = {"K": k, "n": len(cv_s), "p_correct": float((pick == best).mean()), "share_ties": float(ties.mean()),
           "regret": float(regret.mean()), "share_cusum_best": float((best == "cusum").mean())}
    return rows, sel


# --------------------------------------------------------------------------- C. episode rules
def sens_table(run: str, sc: str, strategies) -> pd.DataFrame:
    d = RES / run / "raw" / sc
    if not d.exists():
        return pd.DataFrame()
    x = read_dir(d, lambda x: (x.metric == "sens") & x.strategy.isin(strategies))
    return x.pivot_table(index="rep", columns=["strategy", "method"], values="value")


def rules(scenarios) -> pd.DataFrame:
    rows = []
    for sc in scenarios:
        r = sens_table("review", sc, ["mon_true", "amoc@0.5", "refr30@0.5"])
        nat, ref = r["mon_true"], r["refr30@0.5"]
        assert np.allclose(nat[["cusum", "lr_d14"]], r["amoc@0.5"][["cusum", "lr_d14"]], equal_nan=True)
        row = {"scenario": sc, "n": len(nat), "cusum": nat.cusum.mean(), "landmark_lr": nat.lr.mean(),
               "lr_d14": nat.lr_d14.mean(), "cusum_refr": ref.cusum.mean(), "lr_d14_refr": ref.lr_d14.mean()}
        dn, dr = nat.cusum - nat.lr_d14, ref.cusum - ref.lr_d14
        row.update(d_native=dn.mean(), d_native_mcse=mcse(dn), d_refr=dr.mean(), d_refr_mcse=mcse(dr))
        h = sens_table("harmonised", sc, ["native@0.5", "run@0.5"])
        if len(h):
            j = h["native@0.5"][["cusum"]].join(h["run@0.5"][["cusum"]], rsuffix="_run").join(nat[["cusum", "lr_d14"]], rsuffix="_rev", how="inner")
            assert np.allclose(j.cusum, j.cusum_rev), sc          # same replicates, same CUSUM
            drun = j.cusum_run - j.lr_d14
            row.update(n_run=len(j), cusum_run=j.cusum_run.mean(), d_run=drun.mean(), d_run_mcse=mcse(drun))
        rows.append(row)
    return pd.DataFrame(rows)


def attributable(k: int) -> dict:
    out = {"K": k}
    c = sens_table("review", f"core_K{k}", ["mon_true", "refr30@0.5"])
    n = sens_table("review", f"nullsignal_K{k}", ["mon_true", "refr30@0.5"])
    for st, lab in (("mon_true", "native"), ("refr30@0.5", "refr")):
        out[f"cusum_{lab}"] = c[st].cusum.mean() - n[st].cusum.mean()
        out[f"lr_d14_{lab}"] = c[st].lr_d14.mean() - n[st].lr_d14.mean()
        d14 = [m for m in c[st].columns if m.endswith(("_d14", "_d14_nc"))]
        out[f"best_d14_{lab}"] = max(c[st][m].mean() - n[st][m].mean() for m in d14)
        out[f"cusum_null_{lab}"] = n[st].cusum.mean()
    hc = sens_table("harmonised", f"core_K{k}", ["run@0.5"])
    hn = sens_table("harmonised", f"nullsignal_K{k}", ["run@0.5"])
    if len(hc) and len(hn):
        out["cusum_run"] = hc["run@0.5"].cusum.mean() - hn["run@0.5"].cusum.mean()
        out["cusum_null_run"] = hn["run@0.5"].cusum.mean()
        out["n_null_run"] = len(hn)
    return out


# --------------------------------------------------------------------------- D. alarmed draws
def alarm_draws() -> pd.DataFrame:
    rows = []
    for k in KS:
        x = read_dir(RES / "review" / "raw" / f"core_K{k}",
                     lambda x: (x.metric == "alarm_draws_py") & (x.strategy == "mon_true") & x.method.isin(MAIN_MON))
        for m, g in x.groupby("method"):
            rows.append({"scenario": f"core_K{k}", "method": m, "n": len(g), "alarm_draws_py": g.value.mean()})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- LaTeX
def f2(x, sign=False):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "--"
    s = f"{x:+.2f}" if sign else f"{x:.2f}"
    return s.replace("-", "$-$") if sign else s


def dmc(m, se):
    if m is None or np.isnan(m):
        return "--"
    v = f"{m:+.3f}".replace("+", "$+$").replace("-", "$-$")
    return f"{v} ({se:.3f})"


def tab_rules(rc: pd.DataFrame, att: dict) -> str:
    arms = [("core", "Core"), ("ar", "Autocorrelated errors"), ("drift015", "Faster drift"),
            ("triggered", "Creatinine-triggered diagnosis")]
    lines = []
    for key, lab in arms:
        sub = rc[rc.scenario.str.startswith(key + "_K")].copy()
        sub["K"] = sub.scenario.str.rsplit("_K", n=1).str[1].astype(int)
        sub = sub.sort_values("K")
        for i, (_, x) in enumerate(sub.iterrows()):
            k = int(x.K)
            a = att.get(k) if key == "core" else None
            at = f"{a['cusum_native']:.2f} / {a['lr_d14_native']:.2f}" if a else "--"
            lead = f"\\multirow{{{len(sub)}}}{{*}}{{{lab}}}" if i == 0 else ""
            lines.append(" & ".join([lead, str(k), f2(x.cusum), f2(x.landmark_lr), f2(x.lr_d14),
                                     dmc(x.d_native, x.d_native_mcse), dmc(x.get("d_run", np.nan), x.get("d_run_mcse", np.nan)),
                                     dmc(x.d_refr, x.d_refr_mcse), at]) + " \\\\")
        lines.append("\\midrule")
    lines = lines[:-1]
    cap = ("Supervised detector against CUSUM under three alarm-episode rules (post hoc; $N=200$; 0.5 episodes per "
           "patient-year; true window). Sensitivity of CUSUM, of the landmark LR prediction model and of the 14-day "
           "LR detector (the comparator declared for this table; all six detectors in Appendix Tables~\\ref{tab:detectors} "
           "and~\\ref{tab:adverse}), each under its own episode rule. $\\Delta$: CUSUM minus LR detector, paired by "
           "replicate (MCSE). \\emph{Native}: each method's own rule (CUSUM: every reset alarm; score methods: "
           "consecutive alarmed draws). \\emph{Run}: CUSUM's non-reset statistic is thresholded like every other "
           "score and consecutive alarmed draws form one episode. \\emph{Refractory}: a patient's alarms at most "
           "30 days apart form one episode. --: not available (the run rule was not scored in the arms, and only $K=20$ and 40 have a no-signal control). Attributable: core minus the no-signal control "
           "(approximate, because thresholds are recalibrated in each scenario), native rules, CUSUM / LR detector. "
           "Core: 1{,}000 replicates at $K=5$, 500 otherwise; arms: 250.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:rules}}",
        "\\begin{tabular}{@{}lcrrrlllc@{}}", "\\toprule",
        " & & \\multicolumn{3}{c}{Sensitivity} & \\multicolumn{3}{c}{$\\Delta$ CUSUM $-$ LR detector (MCSE)} & Attributable \\\\",
        "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
        "Scenario & $K$ & CUSUM & Landmark LR & LR detector & Native & Run & Refractory & CUSUM / LR det. \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


def tab_monuncert(mu: pd.DataFrame, ms: pd.DataFrame) -> str:
    lines = []
    for k in KS:
        sub = mu[mu.K == k].set_index("method")
        s = ms[ms.K == k].iloc[0]
        for i, m in enumerate(MON):
            x = sub.loc[m]
            lead = f"\\multirow{{4}}{{*}}{{{k}}}" if i == 0 else ""
            sel = (f"\\multirow{{4}}{{*}}{{{s.p_correct:.2f}}} & \\multirow{{4}}{{*}}{{{s.share_ties:.2f}}} & "
                   f"\\multirow{{4}}{{*}}{{{s.regret:.3f}}}") if i == 0 else " & & "
            lines.append(" & ".join([
                lead, LAB[m], f"{x.sens_cv_mean:.2f} ({x.sens_test_mean:.2f})", f"{x.sens_cv_sd:.2f} ({x.sens_test_sd:.2f})",
                f"{x.sens_rmse:.2f}", f"{x.exact_ci_coverage:.2f}", f"{x.exact_ci_width:.2f}",
                f"{x.fa_cv_sd:.2f} ({x.fa_test_sd:.2f})", f"{x.fa_rmse:.2f}", f"{x.lead_rmse:.1f}", sel]) + " \\\\")
        lines.append("\\midrule")
    lines = lines[:-1]
    cap = ("Uncertainty of internal (5-fold CV) estimates of monitoring performance (pre-specified; core grid, "
           "0.5 alarm episodes per patient-year, study window $[E-30,E-1]$). Each CV estimate is compared with the "
           "same replicate's final method on the test cohort (in brackets: mean or SD of the test values). "
           "Exact CI: Clopper--Pearson 95\\% interval for the estimated sensitivity $j/K$; coverage of the test value "
           "and mean width. Lead: RMSE (days) of the median lead over replicates with a detection in both. "
           "Selection: whether CV sensitivity picks the truly most sensitive of the four burden-matched monitors "
           "(ties broken at random), the share of replicates with tied CV sensitivities at the maximum, and the "
           "mean loss in test sensitivity from the CV choice.")
    return "\n".join([
        "\\begin{table}[htbp]", "\\centering\\scriptsize",
        f"\\caption{{{cap}}}\\label{{tab:monuncert}}",
        "\\begin{tabular}{@{}clrrrrrrrrrrr@{}}", "\\toprule",
        " & & \\multicolumn{5}{c}{Sensitivity} & \\multicolumn{2}{c}{False alarms per patient-year} & Lead & "
        "\\multicolumn{3}{c}{Selection of a monitor} \\\\",
        "\\cmidrule(lr){3-7}\\cmidrule(lr){8-9}\\cmidrule(lr){11-13}",
        "$K$ & Method & CV mean (test) & CV SD (test) & RMSE & Exact CI cover. & Width & CV SD (test) & RMSE & RMSE & "
        "P(correct) & Ties & Regret \\\\",
        "\\midrule", *lines, "\\botrule", "\\end{tabular}", "\\end{table}"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fill", action="store_true", help="fill the blocks in paper/main.tex")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261015)

    sel_rows, mu_rows, ms_rows = [], [], []
    for k in KS:
        d = main_run_core(k)
        sel_rows.append(selection(d, k))
        r, s = monitoring_uncertainty(d, k, rng)
        mu_rows += r
        ms_rows.append(s)
        print(f"core_K{k}: main-run records read", flush=True)
    sel, mu, ms = pd.DataFrame(sel_rows), pd.DataFrame(mu_rows), pd.DataFrame(ms_rows)
    sel.to_csv(OUT / "selection_by_strategy.csv", index=False, float_format="%.5f")
    mu.to_csv(OUT / "monitoring_uncertainty.csv", index=False, float_format="%.5f")
    ms.to_csv(OUT / "monitor_selection.csv", index=False, float_format="%.5f")

    scen = [f"core_K{k}" for k in KS] + [f"{a}_K{k}" for a in ("ar", "drift015", "triggered") for k in (5, 20, 40)]
    rc = rules(scen)
    rc.to_csv(OUT / "rules_comparison.csv", index=False, float_format="%.5f")
    att = {k: attributable(k) for k in (20, 40)}
    pd.DataFrame(att.values()).to_csv(OUT / "attributable.csv", index=False, float_format="%.5f")
    ad = alarm_draws()
    ad.to_csv(OUT / "alarm_draws_core.csv", index=False, float_format="%.5f")

    blocks = {"tab_rules": fit_width(tab_rules(rc, att)), "tab_monuncert": fit_width(tab_monuncert(mu, ms))}
    for name, content in blocks.items():
        (OUT / f"paper_{name}.tex").write_text(content, encoding="utf-8")
    with pd.option_context("display.width", 200, "display.max_columns", 40):
        print(sel.round(3).to_string(index=False))
        print(mu.round(3).to_string(index=False))
        print(ms.round(3).to_string(index=False))
        print(rc.round(3).to_string(index=False))
        print(pd.DataFrame(att.values()).round(3).to_string(index=False))
        print(ad.pivot(index="method", columns="scenario", values="alarm_draws_py").round(2).to_string())
    if args.fill:
        tex_path = ROOT / "paper" / "main.tex"
        raw = tex_path.read_bytes()
        crlf = b"\r\n" in raw
        tex = raw.decode("utf-8").replace("\r\n", "\n")
        tex = fill_blocks(tex, blocks)
        tex_path.write_bytes((tex.replace("\n", "\r\n") if crlf else tex).encode("utf-8"))
        print("filled:", ", ".join(blocks))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
