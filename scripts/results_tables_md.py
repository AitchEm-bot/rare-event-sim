#!/usr/bin/env python
"""Markdown tables for RESULTS.md, generated from the final summaries (no hand transcription).

    python scripts/results_tables_md.py [--run results/full]  -> <run>/tables/results_tables.md
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import report as R    # noqa: E402

LAB = {"calendar": "Calendar", "lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid", "cusum": "CUSUM", "rcv": "RCV rule"}
KS = [5, 10, 20, 40]


def md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(str(c) for c in cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(v) for v in r.tolist()) + " |")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=Path, default=ROOT / "results" / "full")
    args = ap.parse_args()
    td = args.run / "tables"
    e = pd.read_csv(td / "summary_estimates.csv")
    t = pd.read_csv(td / "summary_truth.csv")
    r = pd.read_csv(td / "summary_ranking.csv")
    meta = R.load_meta(args.run)
    out = []

    # 1. true AUROC (H = 30)
    rows = []
    for k in KS:
        sc = f"core_K{k}"
        row = {"K": k, "Oracle": f"{meta[sc]['oracle']['oracle_auroc_h30']:.3f}"}
        for m in LAB:
            x = R.pick(t, scenario=sc, horizon=30, method=m, metric="auroc", strategy="true")
            row[LAB[m]] = f"{x['mean'].iloc[0]:.3f} ({x['sd'].iloc[0]:.3f})"
        rows.append(row)
    out.append("### Table A. True AUROC of the final model, mean (SD over replicates), H = 30 d, N = 200\n\n" + md(pd.DataFrame(rows)))

    # 2. optimism by strategy for each method (H = 30)
    rows = []
    for k in KS:
        sc = f"core_K{k}"
        for m in LAB:
            row = {"K": k, "Method": LAB[m]}
            for st, lab in (("apparent", "Apparent"), ("split", "Split 70/30"), ("cv", "CV pooled"),
                            ("cv_fold", "CV fold-mean"), ("rcv", "Repeated CV"), ("boot", "Bootstrap")):
                x = R.pick(e, scenario=sc, horizon=30, method=m, metric="auroc", strategy=st)
                row[lab] = "--" if x.empty else f"{x['bias'].iloc[0]:+.3f}"
            x = R.pick(e, scenario=sc, horizon=30, method=m, metric="auroc", strategy="cv")
            row["SD of CV estimate"] = f"{x['sd_est'].iloc[0]:.3f}"
            rows.append(row)
    out.append("### Table B. Mean optimism in AUROC (estimate - true), H = 30 d\n\n" + md(pd.DataFrame(rows)))

    # 3. coverage
    rows = []
    for k in KS:
        sc = f"core_K{k}"
        for m in LAB:
            row = {"K": k, "Method": LAB[m]}
            for st, lab in (("split", "Split"), ("cv", "CV pooled"), ("cv_fold", "CV fold t")):
                x = R.pick(e, scenario=sc, horizon=30, method=m, metric="auroc", strategy=st)
                row[f"{lab} coverage"] = f"{100 * x['coverage'].iloc[0]:.0f}%"
                row[f"{lab} width"] = f"{x['width'].iloc[0]:.2f}"
            rows.append(row)
    out.append("### Table C. Coverage of the true AUROC by nominal 95% intervals, and mean width, H = 30 d\n\n" + md(pd.DataFrame(rows)))

    # 3b. Brier, scaled Brier, calibration-in-the-large (probabilistic methods)
    rows = []
    for k in KS:
        sc = f"core_K{k}"
        for m in ("calendar", "lr", "lgbm", "hybrid"):
            g = lambda metric: R.pick(t, scenario=sc, horizon=30, method=m, metric=metric, strategy="true")
            b, sb, ci, oe = g("brier"), g("sbrier"), g("citl"), g("oe")
            row = {"K": k, "Method": LAB[m], "True Brier": f"{b['mean'].iloc[0]:.4f}",
                   "True scaled Brier": f"{sb['mean'].iloc[0]:+.3f} ({sb['sd'].iloc[0]:.3f})"}
            for st, lab in (("apparent", "Apparent"), ("cv", "CV pooled"), ("boot", "Bootstrap")):
                x = R.pick(e, scenario=sc, horizon=30, method=m, metric="sbrier", strategy=st)
                row[f"Scaled Brier optimism: {lab}"] = "--" if x.empty else f"{x['bias'].iloc[0]:+.3f}"
            row["True CITL median [IQR]"] = (f"{ci['median'].iloc[0]:+.2f} [{ci['q250'].iloc[0]:+.2f}, "
                                             f"{ci['q750'].iloc[0]:+.2f}]")
            row["True O/E"] = f"{oe['median'].iloc[0]:.2f}"
            for st, lab in (("apparent", "Apparent"), ("cv", "CV pooled"), ("split", "Split")):
                x = R.pick(e, scenario=sc, horizon=30, method=m, metric="citl", strategy=st)
                row[f"CITL estimate: {lab}"] = "--" if x.empty else f"{x['med_est'].iloc[0]:+.2f}"
            rows.append(row)
    out.append("### Table C2. Brier score, scaled Brier score and calibration-in-the-large, H = 30 d "
               "(true: mean (SD) or median [IQR] over replicates; CITL > 0 = under-prediction)\n\n" + md(pd.DataFrame(rows)))

    # 4. ranking
    rr = r[r.scenario.str.startswith("core_K") & (r.horizon == 30)].copy()
    rr["K"] = rr.scenario.map(R.k_of)
    rows = [{"K": int(x.K), "P(CV picks truly best)": f"{x.p_correct:.2f}", "Regret (AUROC)": f"{x.regret:.3f}",
             "Kendall tau": f"{x.tau:.2f}", "LightGBM vs LR reversed": f"{x.flip_lgbm_vs_lr:.2f}",
             "Calendar truly best": f"{x.best_calendar:.2f}", "CV picks calendar": f"{x.sel_calendar:.2f}"}
            for _, x in rr.sort_values("K").iterrows()]
    out.append("### Table D. Choosing between methods by 5-fold CV (AUROC, H = 30 d)\n\n" + md(pd.DataFrame(rows)))

    # 5. monitoring + negative control
    rows = []
    for sc in [f"core_K{k}" for k in KS] + ["nullsignal_K5", "nullsignal_K20"]:
        for m in ("lr", "lgbm", "hybrid", "cusum", "rcv"):
            g = lambda metric: R.pick(t, scenario=sc, method=m, metric=metric, strategy="mon_true")
            s, fa, ld, bd = g("sens"), g("fa_py"), g("lead"), g("burden_py")
            if s.empty:
                continue
            cv = R.pick(e, scenario=sc, method=m, metric="sens", strategy="mon_cv")
            ap_ = R.pick(e, scenario=sc, method=m, metric="sens", strategy="mon_apparent")
            rows.append({"Scenario": sc, "Method": LAB[m], "Test burden/py": f"{bd['mean'].iloc[0]:.2f}",
                         "Test false alarms/py": f"{fa['mean'].iloc[0]:.2f}",
                         "Sens. true window": f"{s['mean'].iloc[0]:.3f}", "Sens. study window": f"{s['mean_alt'].iloc[0]:.3f}",
                         "Apparent sens.": f"{ap_['mean_est'].iloc[0]:.3f}" if not ap_.empty else "--",
                         "CV sens.": f"{cv['mean_est'].iloc[0]:.3f}" if not cv.empty else "--",
                         "Lead d (true)": f"{ld['median'].iloc[0]:.0f}", "Lead d (study)": f"{ld['median_alt'].iloc[0]:.0f}"})
    out.append("### Table E. Monitoring at 0.5 alarm episodes per patient-year (test cohort), incl. negative control (no creatinine rise)\n\n"
               + md(pd.DataFrame(rows)))

    # 6. arms summary (LR and CUSUM)
    rows = []
    for n in sorted(meta, key=lambda n: (meta[n]["scenario"].get("block", ""), R.k_of(n), n)):
        tr = R.pick(t, scenario=n, horizon=30, method="lr", metric="auroc", strategy="true")
        if tr.empty:
            continue
        g = lambda m, st: R.pick(e, scenario=n, horizon=30, method=m, metric="auroc", strategy=st)
        app, cv, sp = g("lr", "apparent"), g("lr", "cv"), g("lr", "split")
        sl = R.pick(t, scenario=n, method="lr", metric="sens", strategy="mon_true")
        sc_ = R.pick(t, scenario=n, method="cusum", metric="sens", strategy="mon_true")
        cal = R.pick(t, scenario=n, horizon=30, method="calendar", metric="auroc", strategy="true")
        cu = R.pick(t, scenario=n, horizon=30, method="cusum", metric="auroc", strategy="true")
        rows.append({"Scenario": n, "Block": meta[n]["scenario"].get("block"),
                     "Oracle": f"{meta[n]['oracle']['oracle_auroc_h30']:.2f}",
                     "True AUROC cal/LR/CUSUM": f"{cal['mean'].iloc[0]:.2f}/{tr['mean'].iloc[0]:.2f}/{cu['mean'].iloc[0]:.2f}",
                     "LR apparent opt.": f"{app['bias'].iloc[0]:+.3f}", "LR CV opt.": f"{cv['bias'].iloc[0]:+.3f}",
                     "LR CV SD": f"{cv['sd_est'].iloc[0]:.3f}", "LR split cov.": f"{100 * sp['coverage'].iloc[0]:.0f}%",
                     "Sens. LR / CUSUM": f"{sl['mean'].iloc[0]:.2f} / {sc_['mean'].iloc[0]:.2f}"})
    out.append("### Table F. All scenarios (H = 30 d): available discrimination, LR internal validation, monitoring\n\n" + md(pd.DataFrame(rows)))

    (td / "results_tables.md").write_text("\n\n".join(out) + "\n", encoding="utf-8")
    print("written", td / "results_tables.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
