#!/usr/bin/env python
"""Aggregate a run into summary CSVs, figures and LaTeX tables.

    python scripts/make_report.py                     # results/full
    python scripts/make_report.py --run results/pilot

Writes <run>/tables/*.csv|tex, <run>/figures/*.pdf|png and <run>/tables/report_index.json.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import report as R      # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", type=Path, default=ROOT / "results" / "full")
    ap.add_argument("--only", nargs="*", default=None, help="subset of scenarios")
    ap.add_argument("--no-summarise", action="store_true", help="reuse <run>/tables/summary_*.csv")
    args = ap.parse_args()
    if args.no_summarise:
        import pandas as pd
        tdir = args.run / "tables"
        S = {k: pd.read_csv(tdir / f"summary_{k}.csv") for k in ("estimates", "truth", "ranking", "timing")}
        S["meta"] = R.load_meta(args.run)
        S["reps"] = json.loads((tdir / "report_index.json").read_text())["replicates"]
    else:
        S = R.summarise_run(args.run, args.only)
    figs = R.all_figures(S, args.run / "figures")
    tabs = R.write_tables(S, args.run / "tables")
    mc = R.mcse_summary(S)
    if not mc.empty:
        mc.to_csv(args.run / "tables" / "mcse_summary.csv", index=False)
    idx = {"replicates": S["reps"], "figures": figs, "tables": tabs}
    (args.run / "tables" / "report_index.json").write_text(json.dumps(idx, indent=1), encoding="utf-8")
    print(json.dumps(idx, indent=1))
    return 0 if not any(str(x).startswith("FAILED") for x in figs + tabs) else 1


if __name__ == "__main__":
    raise SystemExit(main())
