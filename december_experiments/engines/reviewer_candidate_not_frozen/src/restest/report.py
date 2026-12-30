"""Aggregation of replicate records into performance summaries with Monte Carlo standard
errors, ranking stability, figures and tables (PLAN.md §5, §9).

Conventions
  * estimate rows (apparent, split, cv, cv_fold, rcv, boot, mon_apparent, mon_cv) carry the
    internal estimate in `value` and the truth in `true` (test performance of the final
    model; monitoring: test performance in the prodrome-locked window). `true_alt` is the
    alternative reference (split: the 70% model on test; monitoring: test, study window).
  * optimism = estimate - true; bias = mean optimism over replicates; MCSE = SD / sqrt(n).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

EST_STRATEGIES = ["apparent", "split", "cv", "cv_fold", "rcv", "boot"]
MON_STRATEGIES = ["mon_apparent", "mon_cv"]
METHODS = ["calendar", "lr", "lgbm", "hybrid", "cusum", "rcv"]
MONITORS = ["lr", "lgbm", "hybrid", "cusum", "rcv"]
LABEL = {"calendar": "Calendar", "lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid (CUSUM+LR)",
         "cusum": "CUSUM", "rcv": "RCV rule", "oracle": "Oracle"}
SLABEL = {"apparent": "Apparent", "split": "70/30 split", "cv": "5-fold CV (pooled)",
          "cv_fold": "5-fold CV (fold mean)", "rcv": "5x repeated CV", "boot": "Optimism bootstrap",
          "mon_apparent": "Apparent", "mon_cv": "Cross-validated"}
COLOR = {"calendar": "#7f7f7f", "lr": "#1f77b4", "lgbm": "#2ca02c", "hybrid": "#9467bd",
         "cusum": "#d62728", "rcv": "#8c564b", "oracle": "#000000"}
SCOLOR = {"apparent": "#e41a1c", "split": "#ff7f00", "cv": "#377eb8", "cv_fold": "#80b1d3",
          "rcv": "#1b9e77", "boot": "#984ea3"}
KEYS = ["scenario", "horizon", "method", "strategy", "metric"]


# --------------------------------------------------------------------------- loading
def scenario_names(run_dir) -> list[str]:
    raw = Path(run_dir) / "raw"
    return sorted(p.name for p in raw.iterdir() if p.is_dir()) if raw.exists() else []


def load_scenario(run_dir, name: str) -> pd.DataFrame:
    import pyarrow as pa
    import pyarrow.parquet as pq
    files = sorted((Path(run_dir) / "raw" / name).glob("rep_*.parquet"))
    if not files:
        return pd.DataFrame()
    df = pa.concat_tables([pq.read_table(f) for f in files]).to_pandas()
    for c in ("scenario", "method", "strategy", "metric"):
        df[c] = df[c].astype(str)
    return df


def load_meta(run_dir) -> dict:
    out = {}
    for p in sorted((Path(run_dir) / "scenario_meta").glob("*.json")):
        out[p.stem] = json.loads(p.read_text(encoding="utf-8"))
    return out


# --------------------------------------------------------------------------- summaries
def summarise_estimates(df: pd.DataFrame) -> pd.DataFrame:
    """Bias (optimism), empirical SE, RMSE, CI coverage/width, with MCSEs."""
    d = df[df["strategy"].isin(EST_STRATEGIES + MON_STRATEGIES)].copy()
    if d.empty:
        return pd.DataFrame()
    d["err"] = d["value"] - d["true"]
    d["err2"] = d["err"] ** 2
    d["err_alt"] = d["value"] - d["true_alt"]
    has_ci = np.isfinite(d["ci_lo"]) & np.isfinite(d["ci_hi"]) & np.isfinite(d["true"])
    d["cov"] = np.where(has_ci, ((d["ci_lo"] <= d["true"]) & (d["true"] <= d["ci_hi"])).astype(float), np.nan)
    has_alt = has_ci & np.isfinite(d["true_alt"])
    d["cov_alt"] = np.where(has_alt, ((d["ci_lo"] <= d["true_alt"]) & (d["true_alt"] <= d["ci_hi"])).astype(float),
                            np.nan)
    d["width"] = np.where(has_ci, d["ci_hi"] - d["ci_lo"], np.nan)
    # coverage of the EXPECTED performance (mean truth over development samples), the target that
    # cross-validation estimates according to Bates, Hastie & Tibshirani (2024)
    exp_true = d.groupby(KEYS, observed=True)["true"].transform("mean")
    d["cov_exp"] = np.where(has_ci, ((d["ci_lo"] <= exp_true) & (exp_true <= d["ci_hi"])).astype(float), np.nan)
    g = d.groupby(KEYS, observed=True)
    s = g.agg(n_total=("rep", "count"), n=("err", "count"), n_value=("value", "count"),
              mean_est=("value", "mean"), sd_est=("value", "std"), med_est=("value", "median"),
              mean_true=("true", "mean"), sd_true=("true", "std"), med_true=("true", "median"),
              bias=("err", "mean"), sd_err=("err", "std"), med_err=("err", "median"),
              mse=("err2", "mean"), sd_err2=("err2", "std"),
              bias_alt=("err_alt", "mean"), sd_err_alt=("err_alt", "std"), n_alt=("err_alt", "count"),
              coverage=("cov", "mean"), n_cov=("cov", "count"), cov_alt=("cov_alt", "mean"),
              cov_exp=("cov_exp", "mean"),
              width=("width", "mean"), sd_width=("width", "std"))
    q = g["err"].quantile([0.25, 0.75]).unstack()
    s["q25_err"], s["q75_err"] = q[0.25], q[0.75]
    s = s.reset_index()
    n = s["n"].clip(lower=1)
    s["mcse_bias"] = s["sd_err"] / np.sqrt(n)
    s["rmse"] = np.sqrt(s["mse"])
    with np.errstate(invalid="ignore", divide="ignore"):
        s["mcse_rmse"] = s["sd_err2"] / (2 * s["rmse"] * np.sqrt(n))
        s["mcse_sd_est"] = s["sd_est"] / np.sqrt(2 * (s["n_value"] - 1).clip(lower=1))
        s["mcse_cov"] = np.sqrt(s["coverage"] * (1 - s["coverage"]) / s["n_cov"].clip(lower=1))
        s["mcse_bias_alt"] = s["sd_err_alt"] / np.sqrt(s["n_alt"].clip(lower=1))
    s["undefined_rate"] = 1 - s["n_value"] / s["n_total"]
    return s


def summarise_truth(df: pd.DataFrame) -> pd.DataFrame:
    """Distribution over replicates of TRUE (test-cohort) performance, incl. monitoring/AMOC."""
    d = df[(df["strategy"] == "true") | (df["strategy"] == "mon_true") | df["strategy"].str.startswith("amoc@")]
    if d.empty:
        return pd.DataFrame()
    g = d.groupby(KEYS, observed=True)
    s = g.agg(n=("value", "count"), mean=("value", "mean"), sd=("value", "std"), median=("value", "median"),
              mean_alt=("true_alt", "mean"), sd_alt=("true_alt", "std"), median_alt=("true_alt", "median"))
    q = g["value"].quantile([0.025, 0.25, 0.75, 0.975]).unstack()
    for c in q.columns:
        s[f"q{int(round(c * 1000)):03d}"] = q[c]
    s = s.reset_index()
    s["mcse_mean"] = s["sd"] / np.sqrt(s["n"].clip(lower=1))
    s["mcse_sd"] = s["sd"] / np.sqrt(2 * (s["n"] - 1).clip(lower=1))
    return s


def ranking(df: pd.DataFrame, strategy: str = "cv", metric: str = "auroc", methods=METHODS) -> pd.DataFrame:
    """Per (scenario, horizon): how often internal validation picks the truly best method, the
    regret of its pick, Kendall's tau between estimated and true orders, and pairwise flips."""
    from scipy.stats import kendalltau
    d = df[(df["metric"] == metric) & df["strategy"].isin([strategy, "true"]) & df["method"].isin(methods)]
    if d.empty:
        return pd.DataFrame()
    idx = ["scenario", "horizon", "rep"]
    est = d[d["strategy"] == strategy].pivot_table(index=idx, columns="method", values="value", observed=True)
    tru = d[d["strategy"] == "true"].pivot_table(index=idx, columns="method", values="value", observed=True)
    ms = [m for m in methods if m in est.columns and m in tru.columns]
    est, tru = est[ms].align(tru[ms], join="inner", axis=0)
    E_, T_ = est.to_numpy(float), tru.to_numpy(float)
    ok = np.isfinite(T_).all(axis=1) & np.isfinite(E_).any(axis=1)
    E_, T_ = E_[ok], T_[ok]
    keys = est.index[ok]
    sel = np.nanargmax(np.where(np.isfinite(E_), E_, -np.inf), axis=1)
    best = T_.argmax(axis=1)
    rows = np.arange(len(sel))
    out = pd.DataFrame(index=keys)
    out["correct"] = (sel == best).astype(float)
    out["regret"] = T_.max(axis=1) - T_[rows, sel]
    out["selected"] = np.array(ms)[sel]
    out["truly_best"] = np.array(ms)[best]
    taus = []
    for e, t in zip(E_, T_):
        f = np.isfinite(e)
        taus.append(kendalltau(e[f], t[f]).statistic if f.sum() >= 3 else np.nan)
    out["tau"] = taus
    pairs = [("lgbm", "lr"), ("lr", "calendar"), ("hybrid", "lr"), ("cusum", "rcv"), ("lr", "cusum")]
    for a, b in pairs:
        if a in ms and b in ms:
            ia, ib = ms.index(a), ms.index(b)
            de, dt = E_[:, ia] - E_[:, ib], T_[:, ia] - T_[:, ib]
            out[f"flip_{a}_vs_{b}"] = np.where(np.isfinite(de), (np.sign(de) != np.sign(dt)).astype(float), np.nan)
    out = out.reset_index()
    g = out.groupby(["scenario", "horizon"])
    s = g.agg(n=("correct", "count"), p_correct=("correct", "mean"), regret=("regret", "mean"),
              sd_regret=("regret", "std"), tau=("tau", "mean"), sd_tau=("tau", "std"),
              **{c: (c, "mean") for c in out.columns if c.startswith("flip_")})
    s["mcse_p_correct"] = np.sqrt(s["p_correct"] * (1 - s["p_correct"]) / s["n"])
    s["mcse_regret"] = s["sd_regret"] / np.sqrt(s["n"])
    s["mcse_tau"] = s["sd_tau"] / np.sqrt(s["n"])
    sel_freq = out.groupby(["scenario", "horizon"])["selected"].value_counts(normalize=True).unstack(fill_value=0)
    best_freq = out.groupby(["scenario", "horizon"])["truly_best"].value_counts(normalize=True).unstack(fill_value=0)
    s = s.join(sel_freq.add_prefix("sel_")).join(best_freq.add_prefix("best_"))
    return s.reset_index()


def timing(df: pd.DataFrame) -> pd.DataFrame:
    d = df[df["strategy"] == "_timing"]
    return d.groupby(["scenario", "method"], observed=True)["value"].agg(["mean", "median", "max"]).reset_index()


def summarise_run(run_dir, scenarios=None, log=print) -> dict:
    """Aggregate every scenario of a run; writes CSVs to <run>/tables/."""
    run_dir = Path(run_dir)
    names = scenarios or scenario_names(run_dir)
    est, tru, rk, tm, reps = [], [], [], [], {}
    for name in names:
        df = load_scenario(run_dir, name)
        if df.empty:
            continue
        reps[name] = int(df["rep"].nunique())
        est.append(summarise_estimates(df))
        tru.append(summarise_truth(df))
        rk.append(ranking(df))
        tm.append(timing(df))
        log(f"summarised {name}: {reps[name]} replicates")
    out = {"estimates": pd.concat(est, ignore_index=True) if est else pd.DataFrame(),
           "truth": pd.concat(tru, ignore_index=True) if tru else pd.DataFrame(),
           "ranking": pd.concat(rk, ignore_index=True) if rk else pd.DataFrame(),
           "timing": pd.concat(tm, ignore_index=True) if tm else pd.DataFrame(),
           "reps": reps, "meta": load_meta(run_dir)}
    tdir = run_dir / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    for k in ("estimates", "truth", "ranking", "timing"):
        if not out[k].empty:
            out[k].to_csv(tdir / f"summary_{k}.csv", index=False)
    return out


# --------------------------------------------------------------------------- helpers
def scenario_info(meta: dict) -> pd.DataFrame:
    rows = []
    for name, m in meta.items():
        sc = m["scenario"]
        rows.append({"scenario": name, "block": sc.get("block"), "n_sim": sc.get("n_sim"),
                     "horizons": "/".join(str(h) for h in sc.get("horizons", [])),
                     **{k: v for k, v in (m.get("oracle") or {}).items()}})
    return pd.DataFrame(rows)


def k_of(name: str) -> int:
    import re
    m = re.search(r"_K(\d+)$", name)
    return int(m.group(1)) if m else -1


def pick(s: pd.DataFrame, **kw) -> pd.DataFrame:
    m = np.ones(len(s), bool)
    for k, v in kw.items():
        m &= s[k].isin(v).to_numpy() if isinstance(v, (list, tuple, set)) else (s[k] == v).to_numpy()
    return s[m]


# --------------------------------------------------------------------------- figures
def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "legend.fontsize": 6.8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "figure.dpi": 150, "savefig.dpi": 300,
                         "pdf.fonttype": 42, "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5,
                         "lines.linewidth": 1.2, "lines.markersize": 3.5})
    return plt


def _save(fig, out_dir, name):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(out_dir / f"{name}.png", bbox_inches="tight", dpi=200)


def _core(est: pd.DataFrame, prefix="core_K") -> pd.DataFrame:
    d = est[est["scenario"].str.startswith(prefix)].copy()
    d["K"] = d["scenario"].map(k_of)
    return d


def fig_optimism_vs_events(S, out_dir, metric="auroc", horizon=30, name=None, prefix="core_K"):
    plt = _style()
    est = _core(S["estimates"], prefix)
    d = pick(est, horizon=horizon, metric=metric)
    if d.empty:
        return None
    methods = [m for m in METHODS if m in set(d["method"])]
    fig, axes = plt.subplots(2, 3, figsize=(6.9, 4.3), sharex=True, sharey=True)
    for ax, m in zip(axes.flat, methods):
        for st in ["apparent", "split", "cv", "cv_fold", "rcv", "boot"]:
            x = pick(d, method=m, strategy=st).sort_values("K")
            if x.empty:
                continue
            ax.errorbar(x["K"], x["bias"], yerr=1.96 * x["mcse_bias"], color=SCOLOR[st], marker="o",
                        label=SLABEL[st], capsize=1.5, ls="--" if st == "cv_fold" else "-")
        ax.axhline(0, color="k", lw=0.7)
        ax.set_title(LABEL[m])
        ax.set_xscale("log", base=2)
        ax.set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
    for ax in axes.flat[len(methods):]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        what = "calibration slope" if metric == "slope" else metric.upper()
        ax.set_ylabel(f"Mean optimism in {what}\n(estimate − true)")
    h, l = axes.flat[1].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=6, frameon=False, bbox_to_anchor=(0.5, 1.03))
    fig.supxlabel("Events in the development cohort (K); N = 200 patients", fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    _save(fig, out_dir, name or f"fig1_optimism_vs_events_{metric}_h{horizon}")
    plt.close(fig)
    return fig


def fig_seed_variance(S, out_dir, metric="auroc", horizon=30, name=None):
    plt = _style()
    est = _core(S["estimates"])
    tru = _core(S["truth"])
    d = pick(est, horizon=horizon, metric=metric)
    t = pick(tru, horizon=horizon, metric=metric, strategy="true")
    if d.empty:
        return None
    methods = [m for m in METHODS if m in set(d["method"])]
    fig, axes = plt.subplots(2, 3, figsize=(6.9, 4.3), sharex=True, sharey=True)
    for ax, m in zip(axes.flat, methods):
        # empirical SE of the estimation error (estimate - true performance of the same replicate's final
        # model): what a study's reported value scatters by around the truth it is meant to estimate
        for st in ["apparent", "split", "cv", "cv_fold", "boot"]:
            x = pick(d, method=m, strategy=st).sort_values("K")
            if x.empty:
                continue
            mc = x["sd_err"] / np.sqrt(2 * (x["n_value"] - 1).clip(lower=1))
            ax.errorbar(x["K"], x["sd_err"], yerr=1.96 * mc, color=SCOLOR[st], marker="o",
                        label=SLABEL[st], capsize=1.5, ls="--" if st == "cv_fold" else "-")
        x = pick(t, method=m).sort_values("K")
        ax.errorbar(x["K"], x["sd"], yerr=1.96 * x["mcse_sd"], color="k", ls=":", marker="s",
                    label="SD of true performance (reference)", capsize=1.5)
        ax.set_title(LABEL[m])
        ax.set_xscale("log", base=2)
        ax.set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
        ax.set_ylim(bottom=0)
    for ax in axes.flat[len(methods):]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel(f"SD of error, estimate − true\n({metric.upper()}, across replicates)")
    fig.supxlabel("Events in the development cohort (K); N = 200 patients", fontsize=7.5)
    h, l = axes.flat[1].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.05))
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    _save(fig, out_dir, name or f"fig2_seed_variance_{metric}_h{horizon}")
    plt.close(fig)
    return fig


def fig_amoc(S, out_dir, ks=(5, 40), name=None, prefix="core_K"):
    """Sensitivity and lead time vs false alarms on the test cohort at matched alarm burdens."""
    plt = _style()
    tru = _core(S["truth"], prefix)
    d = tru[tru["strategy"].str.startswith("amoc@")].copy()
    if d.empty:
        return None
    d["target"] = d["strategy"].str.slice(5).astype(float)
    # a run-episode threshold method cannot exceed ~1 episode per patient; drop targets whose
    # achieved test burden falls short of 75% of the target (they are not burden-matched)
    bd = d[d["metric"] == "burden_py"][["K", "method", "target", "mean"]].rename(columns={"mean": "achieved"})
    d = d.merge(bd, on=["K", "method", "target"], how="left")
    d = d[d["achieved"] >= 0.75 * d["target"]]
    ks = [k for k in ks if k in set(d["K"])]
    fig, axes = plt.subplots(3, len(ks), figsize=(3.45 * len(ks), 6.2), sharex=True, squeeze=False)
    for j, k in enumerate(ks):
        for m in MONITORS:
            fa = pick(d, K=k, method=m, metric="fa_py").sort_values("target")
            if fa.empty:
                continue
            se = pick(d, K=k, method=m, metric="sens").sort_values("target")
            ld = pick(d, K=k, method=m, metric="lead").sort_values("target")
            kw = dict(color=COLOR[m], marker="o", label=LABEL[m])
            axes[0, j].plot(fa["mean"].to_numpy(), se["mean"].to_numpy(), **kw)
            axes[1, j].plot(fa["mean"].to_numpy(), ld["mean"].to_numpy(), **kw)
            axes[2, j].plot(fa["mean"].to_numpy(), ld["mean_alt"].to_numpy(), ls="--", **kw)
        axes[0, j].set_title(f"K = {k} development events")
        axes[0, j].set_ylabel("Sensitivity (true window)")
        axes[1, j].set_ylabel("Median lead time, days\n(true window)")
        axes[2, j].set_ylabel("Median lead time, days\n(study window [E−30, E−1])")
        axes[2, j].set_xlabel("False alarms per patient-year (test cohort)")
        for i in range(3):
            axes[i, j].set_xscale("log")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    _save(fig, out_dir, name or "fig3_amoc_lead_vs_false_alarms")
    plt.close(fig)
    return fig


def fig_horizon(S, out_dir, ks=(5, 40), name=None):
    plt = _style()
    est = _core(S["estimates"])
    tru = _core(S["truth"])
    meta = S.get("meta", {})
    ks = [k for k in ks if k in set(tru["K"])]
    if not ks:
        return None
    fig, axes = plt.subplots(len(ks), 2, figsize=(6.9, 2.6 * len(ks)), sharex=True, squeeze=False)
    for i, k in enumerate(ks):
        for m in METHODS:
            t = pick(tru, K=k, method=m, metric="auroc", strategy="true").sort_values("horizon")
            if t.empty:
                continue
            axes[i, 0].errorbar(t["horizon"], t["mean"], yerr=1.96 * t["mcse_mean"], color=COLOR[m],
                                marker="o", label=LABEL[m], capsize=1.5)
            e = pick(est, K=k, method=m, metric="auroc", strategy="cv").sort_values("horizon")
            axes[i, 1].errorbar(e["horizon"], e["bias"], yerr=1.96 * e["mcse_bias"], color=COLOR[m],
                                marker="o", label=LABEL[m], capsize=1.5)
        name_k = f"core_K{k}"
        if name_k in meta:
            o = meta[name_k].get("oracle", {})
            hs = sorted(int(x.split("_h")[1]) for x in o if x.startswith("oracle_auroc_h"))
            axes[i, 0].plot(hs, [o[f"oracle_auroc_h{h}"] for h in hs], color="k", ls=":", marker="x",
                            label="Oracle (ceiling)")
        axes[i, 0].set_ylabel(f"K = {k}\nTrue AUROC (test cohort)")
        axes[i, 1].set_ylabel("Mean optimism of 5-fold CV\n(AUROC)")
        axes[i, 1].axhline(0, color="k", lw=0.7)
        axes[i, 0].axhline(0.5, color="0.5", lw=0.6, ls="--")
    for ax in axes[-1]:
        ax.set_xlabel("Prediction horizon H (days)")
        ax.set_xticks([14, 30, 60])
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    _save(fig, out_dir, name or "fig4_horizon_sensitivity")
    plt.close(fig)
    return fig


def fig_coverage(S, out_dir, metric="auroc", horizon=30, name=None):
    plt = _style()
    est = _core(S["estimates"])
    d = pick(est, horizon=horizon, metric=metric, strategy=["split", "cv", "cv_fold"])
    if d.empty:
        return None
    fig, axes = plt.subplots(2, 3, figsize=(6.9, 4.0), sharex=True, sharey="row")
    for j, st in enumerate(["split", "cv", "cv_fold"]):
        for m in METHODS:
            x = pick(d, method=m, strategy=st).sort_values("K")
            if x.empty:
                continue
            axes[0, j].errorbar(x["K"], x["coverage"], yerr=1.96 * x["mcse_cov"], color=COLOR[m], marker="o",
                                label=LABEL[m], capsize=1.5)
            axes[1, j].plot(x["K"], x["width"], color=COLOR[m], marker="o", label=LABEL[m])
        axes[0, j].axhline(0.95, color="k", lw=0.7, ls="--")
        axes[0, j].set_title({"split": "70/30 split, bootstrap CI", "cv": "5-fold CV pooled, bootstrap CI",
                              "cv_fold": "5-fold CV, t-interval of fold means"}[st])
        axes[1, j].set_xlabel("Events (K), N = 200")
        for i in range(2):
            axes[i, j].set_xscale("log", base=2)
            axes[i, j].set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
    axes[0, 0].set_ylabel("Coverage of true AUROC\n(nominal 95%)")
    axes[1, 0].set_ylabel("Mean CI width")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=6, frameon=False, bbox_to_anchor=(0.5, 1.03))
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    _save(fig, out_dir, name or f"fig5_ci_coverage_{metric}_h{horizon}")
    plt.close(fig)
    return fig


def fig_ranking(S, out_dir, horizon=30, name=None):
    plt = _style()
    r = S["ranking"]
    if r.empty:
        return None
    r = r[r["scenario"].str.startswith("core_K") & (r["horizon"] == horizon)].copy()
    if r.empty:
        return None
    r["K"] = r["scenario"].map(k_of)
    r = r.sort_values("K")
    fig, axes = plt.subplots(1, 3, figsize=(6.9, 2.2))
    axes[0].errorbar(r["K"], r["p_correct"], yerr=1.96 * r["mcse_p_correct"], marker="o", color="k", capsize=1.5)
    axes[0].axhline(1 / 6, color="0.5", ls=":", lw=0.8)
    axes[0].set_ylim(0, max(0.6, float(r["p_correct"].max()) + 0.1))
    axes[0].set_ylabel("P(CV picks the truly best method)")
    axes[1].errorbar(r["K"], r["regret"], yerr=1.96 * r["mcse_regret"], marker="o", color="k", capsize=1.5)
    axes[1].set_ylabel("Mean regret in true AUROC")
    for c, lab in (("flip_lgbm_vs_lr", "LightGBM vs LR"), ("flip_lr_vs_calendar", "LR vs Calendar"),
                   ("flip_hybrid_vs_lr", "Hybrid vs LR"), ("flip_lr_vs_cusum", "LR vs CUSUM")):
        if c in r:
            axes[2].plot(r["K"], r[c], marker="o", label=lab)
    axes[2].set_ylabel("P(CV order of pair is wrong)")
    axes[2].legend(frameon=False)
    for ax in axes:
        ax.set_xscale("log", base=2)
        ax.set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
        ax.set_xlabel("Events (K), N = 200")
    fig.tight_layout()
    _save(fig, out_dir, name or f"fig6_ranking_stability_h{horizon}")
    plt.close(fig)
    return fig


ARM_ORDER = ["core", "oat_prodrome", "oat_signal", "oat_noise", "oat_missing", "oat_frequency",
             "realism_ipv", "realism_excursion", "realism_retest", "realism_subclinical",
             "bracket_easy", "bracket_hard", "control_null_signal"]


PRETTY = [("core", "Core"), ("prodrome28", "Prodrome 28 d"), ("prodrome7", "Prodrome 7 d"),
          ("signal015", "Rise 15%"), ("signal050", "Rise 50%"), ("noise005", "Noise 0.05"),
          ("noise010", "Noise 0.10"), ("missing000", "No missing draws"), ("missing030", "30% missing"),
          ("freqintensive", "Intensive draws"), ("freqsparse", "Sparse draws"), ("ipvnull", "No IPV effect"),
          ("excursion02", "Excursions 0.2/yr"), ("excursion08", "Excursions 0.8/yr"),
          ("retest", "Informative re-test"), ("subclinical025", "25% subclinical"), ("easy", "Easy bracket"),
          ("hard", "Hard bracket"), ("nullsignal", "No rise (control)")]


def pretty_name(n: str) -> str:
    import re
    m = re.match(r"N(\d+)_K(\d+)$", n)
    if m:
        return f"N = {m.group(1)}, K = {m.group(2)}"
    stem = n.rsplit("_K", 1)[0]
    lab = dict(PRETTY).get(stem, stem)
    return f"{lab}, K = {k_of(n)}"


def fig_arms(S, out_dir, ks=(5, 20), methods=("lr", "lgbm", "cusum"), horizon=30, name=None):
    """Dot plot: true AUROC and CV optimism across one-at-a-time and realism arms."""
    plt = _style()
    meta = S.get("meta", {})
    est, tru = S["estimates"], S["truth"]
    if est.empty:
        return None
    blocks = {n: m["scenario"].get("block") for n, m in meta.items()}
    names = [n for n in sorted(blocks, key=lambda n: (ARM_ORDER.index(blocks[n]) if blocks[n] in ARM_ORDER else 99, n))
             if k_of(n) in ks and blocks[n] in ARM_ORDER]
    if not names:
        return None
    names = [n for n in names if n in set(tru["scenario"])]
    if not names:
        return None
    fig, axes = plt.subplots(1, 3, figsize=(6.9, 0.16 * len(names) + 1.3), sharey=True)
    ypos = {n: i for i, n in enumerate(names[::-1])}
    off = {m: (j - (len(methods) - 1) / 2) * 0.22 for j, m in enumerate(methods)}
    for m in methods:
        t = pick(tru, horizon=horizon, method=m, metric="auroc", strategy="true")
        e = pick(est, horizon=horizon, method=m, metric="auroc", strategy="cv")
        s = pick(tru, method=m, metric="sens", strategy="mon_true")
        for n in names:
            tt, ee, ss = t[t["scenario"] == n], e[e["scenario"] == n], s[s["scenario"] == n]
            if tt.empty:
                continue
            y = ypos[n] + off[m]
            axes[0].errorbar(tt["mean"], [y], xerr=1.96 * tt["mcse_mean"], color=COLOR[m], marker="o", ms=2.6,
                             label=LABEL[m] if n == names[0] else None)
            axes[1].errorbar(ee["bias"], [y], xerr=1.96 * ee["mcse_bias"], color=COLOR[m], marker="o", ms=2.6)
            if not ss.empty:
                axes[2].errorbar(ss["mean"], [y], xerr=1.96 * ss["mcse_mean"], color=COLOR[m], marker="o", ms=2.6)
    axes[0].set_yticks([ypos[n] for n in names], [pretty_name(n) for n in names], fontsize=6)
    axes[0].set_xlabel("True AUROC of final model")
    axes[1].set_xlabel("Mean optimism of\n5-fold CV (AUROC)")
    axes[2].set_xlabel("Sensitivity at 0.5 alarms per\npatient-year (true window)")
    axes[1].axvline(0, color="k", lw=0.7)
    axes[0].axvline(0.5, color="0.5", lw=0.6, ls="--")
    for n in names:
        if n.startswith("core_"):
            for ax in axes:
                ax.axhspan(ypos[n] - 0.5, ypos[n] + 0.5, color="0.9", zorder=0)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=len(methods), frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    _save(fig, out_dir, name or "fig7_arms")
    plt.close(fig)
    return fig


def fig_monitoring_internal_vs_true(S, out_dir, ks=(5, 10, 20, 40), name=None):
    """Monitoring at burden 0.5/py: internal (CV, study window) vs test (study / true window)."""
    plt = _style()
    est = _core(S["estimates"])
    tru = _core(S["truth"])
    if est.empty:
        return None
    fig, axes = plt.subplots(1, 2, figsize=(6.9, 2.5))
    for m in MONITORS:
        e = pick(est, method=m, strategy="mon_cv", metric="sens").sort_values("K")
        t = pick(tru, method=m, strategy="mon_true", metric="sens").sort_values("K")
        if e.empty:
            continue
        axes[0].plot(e["K"], e["mean_est"], color=COLOR[m], marker="o", ls="-", label=f"{LABEL[m]}")
        axes[0].plot(t["K"], t["mean_alt"], color=COLOR[m], marker="s", ls="--")
        axes[0].plot(t["K"], t["mean"], color=COLOR[m], marker="^", ls=":")
        el = pick(est, method=m, strategy="mon_cv", metric="lead").sort_values("K")
        tl = pick(tru, method=m, strategy="mon_true", metric="lead").sort_values("K")
        axes[1].plot(el["K"], el["mean_est"], color=COLOR[m], marker="o", ls="-")
        axes[1].plot(tl["K"], tl["mean_alt"], color=COLOR[m], marker="s", ls="--")
        axes[1].plot(tl["K"], tl["mean"], color=COLOR[m], marker="^", ls=":")
    axes[0].set_ylabel("Sensitivity at 0.5 alarms/patient-year")
    axes[1].set_ylabel("Median lead time (days)")
    for ax in axes:
        ax.set_xscale("log", base=2)
        ax.set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
        ax.set_xlabel("Events (K), N = 200")
    from matplotlib.lines import Line2D
    style = [Line2D([], [], color="k", ls="-", marker="o", label="internal CV, study window"),
             Line2D([], [], color="k", ls="--", marker="s", label="test, study window"),
             Line2D([], [], color="k", ls=":", marker="^", label="test, true (prodrome) window")]
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h + style, l + [s.get_label() for s in style], loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 1.12))
    fig.tight_layout()
    _save(fig, out_dir, name or "fig8_monitoring_internal_vs_true")
    plt.close(fig)
    return fig


def fig_n_arm(S, out_dir, horizon=30, name=None):
    """Cohort-size arm: fixed K = 10 with N varying, and fixed prevalence 5%."""
    plt = _style()
    meta = S.get("meta", {})
    est, tru = S["estimates"], S["truth"]
    rows = []
    for n, m in meta.items():
        b = m["scenario"].get("block")
        if b in ("n_fixed_events", "n_fixed_prevalence") or n in ("core_K10", "core_K5"):
            import re
            mm = re.match(r"N(\d+)_K(\d+)", n)
            N = int(mm.group(1)) if mm else 200
            rows.append((n, b if mm else ("n_fixed_events" if n == "core_K10" else "n_fixed_prevalence"), N))
    if not rows:
        return None
    fig, axes = plt.subplots(1, 2, figsize=(6.9, 2.4), sharey=False)
    for j, blk in enumerate(["n_fixed_events", "n_fixed_prevalence"]):
        sel = sorted([r for r in rows if r[1] == blk], key=lambda r: r[2])
        if not sel:
            continue
        for m in ("lr", "lgbm", "cusum"):
            xs, tv, cv = [], [], []
            for n, _, N in sel:
                t = pick(tru, scenario=n, horizon=horizon, method=m, metric="auroc", strategy="true")
                e = pick(est, scenario=n, horizon=horizon, method=m, metric="auroc", strategy="cv")
                if t.empty or e.empty:
                    continue
                xs.append(N)
                tv.append(float(t["mean"].iloc[0]))
                cv.append(float(e["mean_est"].iloc[0]))
            axes[j].plot(xs, tv, color=COLOR[m], marker="o", label=f"{LABEL[m]} true")
            axes[j].plot(xs, cv, color=COLOR[m], marker="s", ls="--", label=f"{LABEL[m]} CV estimate")
        axes[j].set_xscale("log")
        axes[j].set_xlabel("Development cohort size N")
        axes[j].set_title("Fixed K = 10 events" if blk == "n_fixed_events" else "Fixed prevalence 5%")
    axes[0].set_ylabel("AUROC (mean over replicates)")
    axes[1].legend(frameon=False, fontsize=6, ncol=2)
    fig.tight_layout()
    _save(fig, out_dir, name or "fig9_cohort_size")
    plt.close(fig)
    return fig


def all_figures(S, out_dir) -> list[str]:
    made = []
    for fn, kw in ((fig_optimism_vs_events, {}), (fig_optimism_vs_events, {"metric": "auprc"}),
                   (fig_optimism_vs_events, {"metric": "slope"}),
                   (fig_seed_variance, {}), (fig_amoc, {}), (fig_horizon, {}), (fig_coverage, {}),
                   (fig_ranking, {}), (fig_arms, {}), (fig_monitoring_internal_vs_true, {}), (fig_n_arm, {}),
                   (fig_optimism_vs_events, {"prefix": "easy_K", "name": "figS_optimism_easy_bracket"}),
                   (fig_optimism_vs_events, {"prefix": "hard_K", "name": "figS_optimism_hard_bracket"})):
        try:
            if fn(S, out_dir, **kw) is not None:
                made.append(fn.__name__ + (f"({kw})" if kw else ""))
        except Exception as exc:          # a missing block must not stop the report
            made.append(f"FAILED {fn.__name__}{kw}: {exc!r}")
    return made


# --------------------------------------------------------------------------- tables
def _fmt(x, nd=3):
    return "" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{nd}f}"


def latex_table(df: pd.DataFrame, caption: str, label: str, colfmt: str | None = None, note: str = "",
                size: str = "\\footnotesize") -> str:
    cols = list(df.columns)
    colfmt = colfmt or "l" + "r" * (len(cols) - 1)
    esc = lambda s: str(s).replace("_", "\\_").replace("%", "\\%").replace("&", "\\&")
    lines = ["\\begin{table}[htbp]", "\\centering", size, f"\\caption{{{caption}}}", f"\\label{{{label}}}",
             f"\\begin{{tabular}}{{{colfmt}}}", "\\toprule", " & ".join(esc(c) for c in cols) + " \\\\", "\\midrule"]
    for _, r in df.iterrows():
        lines.append(" & ".join(esc(v) for v in r.tolist()) + " \\\\")
    lines += ["\\botrule" if False else "\\bottomrule", "\\end{tabular}"]
    if note:
        lines.append(f"\\par\\smallskip\\parbox{{0.95\\linewidth}}{{\\scriptsize {note}}}")
    lines.append("\\end{table}")
    return "\n".join(lines)


def table_core(S, horizon=30, metric="auroc") -> pd.DataFrame:
    est, tru = _core(S["estimates"]), _core(S["truth"])
    rows = []
    for k in sorted(set(tru["K"])):
        for m in METHODS:
            t = pick(tru, K=k, horizon=horizon, method=m, metric=metric, strategy="true")
            if t.empty:
                continue
            row = {"K": k, "Method": LABEL[m],
                   "True mean (SD)": f"{t['mean'].iloc[0]:.3f} ({t['sd'].iloc[0]:.3f})"}
            for st in ["apparent", "split", "cv", "rcv", "boot"]:
                e = pick(est, K=k, horizon=horizon, method=m, metric=metric, strategy=st)
                row[SLABEL[st]] = (f"{e['bias'].iloc[0]:+.3f} ({e['mcse_bias'].iloc[0]:.3f})" if not e.empty
                                   else "--")
            e = pick(est, K=k, horizon=horizon, method=m, metric=metric, strategy="cv")
            row["SD of CV est."] = f"{e['sd_est'].iloc[0]:.3f}" if not e.empty else "--"
            rows.append(row)
    return pd.DataFrame(rows)


def table_calibration(S, horizon=30) -> pd.DataFrame:
    est, tru = _core(S["estimates"]), _core(S["truth"])
    rows = []
    for k in sorted(set(tru["K"])):
        for m in ["calendar", "lr", "lgbm", "hybrid"]:
            t = pick(tru, K=k, horizon=horizon, method=m, metric="slope", strategy="true")
            if t.empty:
                continue
            ti = pick(tru, K=k, horizon=horizon, method=m, metric="citl", strategy="true")
            tb = pick(tru, K=k, horizon=horizon, method=m, metric="sbrier", strategy="true")
            row = {"K": k, "Method": LABEL[m],
                   "True slope, median [IQR]": f"{t['median'].iloc[0]:.2f} [{t['q250'].iloc[0]:.2f}, {t['q750'].iloc[0]:.2f}]",
                   "True CITL, median": f"{ti['median'].iloc[0]:+.2f}",
                   "True scaled Brier, mean": f"{tb['mean'].iloc[0]:+.4f}"}
            for st in ["apparent", "cv", "boot"]:
                e = pick(est, K=k, horizon=horizon, method=m, metric="slope", strategy=st)
                row[f"{SLABEL[st]} slope, median"] = f"{e['med_est'].iloc[0]:.2f}" if not e.empty else "--"
            rows.append(row)
    return pd.DataFrame(rows)


def table_monitoring(S, target_strategy="mon_true") -> pd.DataFrame:
    est, tru = _core(S["estimates"]), _core(S["truth"])
    rows = []
    for k in sorted(set(tru["K"])):
        for m in MONITORS:
            g = lambda metric: pick(tru, K=k, method=m, metric=metric, strategy=target_strategy)
            s, fa, ld, bd = g("sens"), g("fa_py"), g("lead"), g("burden_py")
            if s.empty:
                continue
            ce = pick(est, K=k, method=m, metric="sens", strategy="mon_cv")
            cl = pick(est, K=k, method=m, metric="lead", strategy="mon_cv")
            rows.append({"K": k, "Method": LABEL[m],
                         "Test sens. (true win.)": f"{s['mean'].iloc[0]:.3f}",
                         "Test sens. (study win.)": f"{s['mean_alt'].iloc[0]:.3f}",
                         "CV sens. (study win.)": f"{ce['mean_est'].iloc[0]:.3f}" if not ce.empty else "--",
                         "Test FA/py": f"{fa['mean'].iloc[0]:.2f}",
                         "Test burden/py": f"{bd['mean'].iloc[0]:.2f}",
                         "Lead, d (true win.)": f"{ld['median'].iloc[0]:.1f}",
                         "Lead, d (study win.)": f"{ld['median_alt'].iloc[0]:.1f}",
                         "CV lead, d (study)": f"{cl['med_est'].iloc[0]:.1f}" if not cl.empty else "--"})
    return pd.DataFrame(rows)


def table_ranking(S, horizon=30) -> pd.DataFrame:
    r = S["ranking"]
    r = r[r["scenario"].str.startswith("core_K") & (r["horizon"] == horizon)].copy()
    r["K"] = r["scenario"].map(k_of)
    rows = []
    for _, x in r.sort_values("K").iterrows():
        best_cols = [c for c in r.columns if c.startswith("best_")]
        top = max(best_cols, key=lambda c: x[c]) if best_cols else None
        rows.append({"K": int(x["K"]), "P(correct pick)": f"{x['p_correct']:.2f} ({x['mcse_p_correct']:.2f})",
                     "Regret (AUROC)": f"{x['regret']:.3f}", "Kendall tau": f"{x['tau']:.2f}",
                     "LGBM vs LR flipped": _fmt(x.get("flip_lgbm_vs_lr"), 2),
                     "LR vs Calendar flipped": _fmt(x.get("flip_lr_vs_calendar"), 2),
                     "Most often truly best": f"{LABEL.get(top[5:], top[5:])} ({x[top]:.2f})" if top else ""})
    return pd.DataFrame(rows)


FIDELITY_TARGETS = {
    "F1_resid_sd": ("Within-patient SD of log-creatinine (pure noise)", "0.05-0.10 (CV 5-10%)"),
    "F1_sigma_hat_robust": ("Robust pooled within-patient SD (estimator)", "close to sigma_w"),
    "F2_draws_per_nonevent_patient": ("Draws per non-event patient (d30-365)", "~23 x (1 - m) minus spacing"),
    "F3_baseline_egfr_median": ("Median baseline eGFR (CKD-EPI 2021)", "plausible first-year (flag only)"),
    "F3_baseline_creatinine_median": ("Median baseline creatinine (mg/dL)", "1.2-1.6 (assumption)"),
    "F4_observed_trough_cv_median": ("Median observed tacrolimus CV", "~0.2-0.3 (Benning 2026 bins)"),
    "F5_prevalence_weighted": ("Event prevalence (weighted)", "design K/N"),
    "F6_event_day_median": ("Median event day", "early (most within 6 months)"),
    "F6_share_events_by_day180": ("Share of events by day 180", "majority"),
    "F7_true_rise_median": ("Median true rise at diagnosis", "0.30 default"),
    "F7_observed_ratio_last_predx_median": ("Median observed last pre-diagnosis ratio to baseline", "mostly >= 1.2"),
    "F7_share_ratio_ge_1.2": ("Share of events with last pre-diagnosis ratio >= 1.2", "majority at default"),
    "F8_nonevent_any_draw_ge_1.2x_baseline": ("Non-event patients with any draw >= 1.2 x baseline", "~0.2-0.4 (flag)"),
    "F8_nonevent_rcv_rule_alarm_share": ("Non-event patients with an RCV-rule alarm", "(reported)"),
    "F9_egfr_recompute_max_abs_diff": ("eGFR recomputation max abs. difference", "0"),
}


def table_fidelity(meta: dict, scenarios=("core_K10", "noise010_K5", "missing030_K5", "freqsparse_K5",
                                          "excursion08_K5", "retest_K5", "subclinical025_K5")) -> pd.DataFrame:
    rows = []
    present = [s for s in scenarios if s in meta]
    for key, (desc, target) in FIDELITY_TARGETS.items():
        row = {"Check": key.split("_")[0], "Quantity": desc, "Target": target}
        for s in present:
            v = meta[s].get("fidelity", {}).get(key)
            row[s] = _fmt(v, 3) if isinstance(v, (int, float)) else str(v)
        rows.append(row)
    return pd.DataFrame(rows)


def write_tables(S, out_dir) -> list[str]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    made = []
    specs = [
        ("table2_core_auroc_h30", lambda: table_core(S), "Optimism of internal validation (AUROC, H = 30 d, N = 200). "
         "Entries are mean optimism (estimate minus true performance of the final model) with Monte Carlo SE in "
         "parentheses.", "tab:core"),
        ("table2b_core_auprc_h30", lambda: table_core(S, metric="auprc"), "As Table~\\ref{tab:core} for AUPRC.",
         "tab:core-auprc"),
        ("table3_calibration_h30", lambda: table_calibration(S), "Calibration of probabilistic methods (H = 30 d).",
         "tab:calibration"),
        ("table4_monitoring", lambda: table_monitoring(S), "Monitoring at a matched alarm burden of 0.5 episodes per "
         "patient-year (H = 30 d thresholds).", "tab:monitoring"),
        ("table5_ranking_h30", lambda: table_ranking(S), "Stability of method ranking by 5-fold CV (AUROC, H = 30 d).",
         "tab:ranking"),
        ("table6_fidelity", lambda: table_fidelity(S.get("meta", {})), "Fidelity diagnostics of the synthetic test "
         "cohorts against literature targets.", "tab:fidelity"),
    ]
    for fname, fn, cap, lab in specs:
        try:
            t = fn()
        except Exception as exc:
            made.append(f"FAILED {fname}: {exc!r}")
            continue
        if t is None or t.empty:
            continue
        t.to_csv(out_dir / f"{fname}.csv", index=False)
        (out_dir / f"{fname}.tex").write_text(latex_table(t, cap, lab), encoding="utf-8")
        made.append(fname)
    info = scenario_info(S.get("meta", {}))
    if not info.empty:
        # A scenario's archived metadata can predate additional replicates
        # (e.g. core_K5 was extended from 500 to 1000). Report observed counts.
        observed = info["scenario"].map(S.get("reps", {}))
        info["n_sim"] = observed.fillna(info["n_sim"]).astype(int)
        info.to_csv(out_dir / "table1_scenarios.csv", index=False)
        made.append("table1_scenarios")
    return made


def mcse_summary(S) -> pd.DataFrame:
    """Largest Monte Carlo SEs of the headline estimands (n_sim justification)."""
    est = S["estimates"]
    if est.empty:
        return pd.DataFrame()
    d = est[est["metric"].isin(["auroc", "auprc", "sens", "lead"]) &
            est["strategy"].isin(["apparent", "split", "cv", "boot", "mon_cv"])]
    return (d.groupby(["metric", "strategy"])
             .agg(max_mcse_bias=("mcse_bias", "max"), median_mcse_bias=("mcse_bias", "median"),
                  max_mcse_cov=("mcse_cov", "max"), min_n=("n", "min"))
             .reset_index())
