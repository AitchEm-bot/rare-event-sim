#!/usr/bin/env python
"""Misleading-claim rates pre-specified in notes/PLAN.md (performance measures table), core grid.

    python scripts/misleading_claims.py           # table + results/full/tables/paper_tab_misleading.tex
    python scripts/misleading_claims.py --fill    # also fills %<<tab_misleading>> in paper/main.tex

For each method, internal-validation strategy and K (landmark AUROC, H = 30 days):
  p_over     P(estimate >= true + 0.05)            false reassurance
  p_under    P(estimate <= true - 0.05)
  p_sig      P(lower CI > 0.5 | true < 0.55)       "significant" discrimination claimed for a near-useless model
  n_sig_den  number of replicates with true < 0.55 (denominator of p_sig)
"true" is the final model's true AUROC on the test cohort, as in Table 2 of the paper.
Output: results/full/tables/misleading_claims.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
RAW = ROOT / "results" / "full" / "raw"
OUT = ROOT / "results" / "full" / "tables" / "misleading_claims.csv"
STRATEGIES = ["apparent", "split", "cv", "cv_fold", "boot"]
METHODS = {"calendar": "Calendar", "lr": "LR", "lgbm": "LightGBM", "hybrid": "Hybrid"}
STRAT_NAMES = {"apparent": "Apparent", "split": "Split", "cv": "CV pooled", "cv_fold": "CV fold-mean",
               "boot": "Bootstrap"}
KS = [5, 10, 20, 40]


def latex_table(out: pd.DataFrame) -> str:
    sig = out[(out.method == "lr") & (out.K == 5)].set_index("strategy")
    n_den = int(sig.loc["split", "n_sig_den"])
    lines = [
        r"\begin{table}[htbp]",
        r"\centering\footnotesize",
        r"\caption{Misleading-claim rates pre-specified in the analysis plan (core grid, landmark AUROC, $H=30$ "
        r"days): percentage of replicates in which the internal estimate exceeded the final model's true AUROC by "
        r"at least 0.05 (over) or fell short of it by at least 0.05 (under). The optimism bootstrap was run for "
        r"the calendar model and LR only. Among LR models whose true AUROC was below 0.55 at $K=5$ "
        rf"({n_den} of 1{{,}}000 replicates), the 95\% interval excluded 0.5 in "
        rf"{100 * sig.loc['split', 'p_sig']:.0f}\% of replicates for the split sample, "
        rf"{100 * sig.loc['cv', 'p_sig']:.0f}\% for pooled CV and {100 * sig.loc['cv_fold', 'p_sig']:.0f}\% "
        r"for the fold-mean CV.}\label{tab:misleading}",
        r"\begin{tabular}{@{}llrrrrrrrr@{}}",
        r"\toprule",
        r" & & \multicolumn{4}{c}{Over by $\geq 0.05$ (\%)} & \multicolumn{4}{c}{Under by $\geq 0.05$ (\%)} \\",
        r"\cmidrule(lr){3-6}\cmidrule(lr){7-10}",
        r"Method & Strategy & $K=5$ & 10 & 20 & 40 & $K=5$ & 10 & 20 & 40 \\",
        r"\midrule",
    ]
    for i, (m, mname) in enumerate(METHODS.items()):
        first = True
        for s in STRATEGIES:
            g = out[(out.method == m) & (out.strategy == s)].set_index("K")
            if g.empty:
                continue
            cells = [f"{100 * g.loc[k, 'p_over']:.0f}" for k in KS] + [f"{100 * g.loc[k, 'p_under']:.0f}" for k in KS]
            lines.append(f"{mname if first else ''} & {STRAT_NAMES[s]} & " + " & ".join(cells) + r" \\")
            first = False
        if i < len(METHODS) - 1:
            lines.append(r"\midrule")
    lines += [r"\botrule", r"\end{tabular}", r"\end{table}"]
    return "\n".join(lines)


def load_core() -> pd.DataFrame:
    frames = []
    for d in sorted(RAW.glob("core_K*")):
        t = pa.concat_tables([pq.read_table(f, columns=["scenario", "rep", "horizon", "method", "strategy",
                                                         "metric", "value", "true", "ci_lo"])
                              for f in sorted(d.glob("rep_*.parquet"))]).to_pandas()
        frames.append(t[(t.horizon == 30) & (t.metric == "auroc") & t.strategy.isin(STRATEGIES)])
    return pd.concat(frames, ignore_index=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fill", action="store_true")
    args = ap.parse_args()
    df = load_core().dropna(subset=["value", "true"])
    df["K"] = df.scenario.str.extract(r"K(\d+)").astype(int)
    rows = []
    for (k, m, s), g in df.groupby(["K", "method", "strategy"]):
        den = g[g["true"] < 0.55]
        rows.append({"K": k, "method": m, "strategy": s, "n": len(g),
                     "p_over": (g.value >= g["true"] + 0.05).mean(),
                     "p_under": (g.value <= g["true"] - 0.05).mean(),
                     "p_sig": (den.ci_lo > 0.5).mean() if len(den) and den.ci_lo.notna().any() else float("nan"),
                     "n_sig_den": len(den)})
    out = pd.DataFrame(rows).sort_values(["method", "strategy", "K"])
    OUT.write_text(out.to_csv(index=False, float_format="%.4f"), encoding="utf-8")
    tex = latex_table(out)
    (OUT.parent / "paper_tab_misleading.tex").write_text(tex, encoding="utf-8")
    if args.fill:
        from paper_assets import fill_blocks
        p = ROOT / "paper" / "main.tex"
        p.write_text(fill_blocks(p.read_text(encoding="utf-8"), {"tab_misleading": tex}), encoding="utf-8")
    print(out.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
