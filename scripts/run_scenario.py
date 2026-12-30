#!/usr/bin/env python
"""Run ONE scenario (serially, or in parallel with --workers).

    python scripts/run_scenario.py --scenario core_K5 --reps 500
    python scripts/run_scenario.py --scenario core_K5 --reps 10 --workers 8 --out results/try
    python scripts/run_scenario.py --smoke            # tiny end-to-end configuration

Outputs: <out>/raw/<scenario>/rep_XXXX.parquet (resumable), <out>/cache/<scenario>_test.joblib.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C                       # noqa: E402
from restest.grid import run_grid                     # noqa: E402
from restest.runner import run_scenario_serial        # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenario", help="scenario name from configs/grid.yaml")
    ap.add_argument("--grid", type=Path, default=ROOT / "configs" / "grid.yaml")
    ap.add_argument("--reps", type=int, default=None, help="replicates (default: the scenario's n_sim)")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "single")
    ap.add_argument("--smoke", action="store_true", help="tiny configuration (configs/smoke.yaml)")
    args = ap.parse_args()

    if args.smoke:
        cfg = C.smoke_config()
        reps = range(1, (args.reps or cfg["scenario"]["n_sim"]) + 1)
        run_scenario_serial(cfg, reps, args.out, args.out / "cache")
        return 0
    if not args.scenario:
        ap.error("--scenario or --smoke is required")
    spec = {s["name"]: s for s in C.load_grid(args.grid)}
    if args.scenario not in spec:
        ap.error(f"unknown scenario {args.scenario}; choose from {sorted(spec)}")
    scen = spec[args.scenario]
    if args.workers <= 1:
        cfg = C.scenario_config(scen)
        reps = range(1, (args.reps or cfg["scenario"]["n_sim"]) + 1)
        run_scenario_serial(cfg, reps, args.out, args.out / "cache")
        return 0
    return 1 if run_grid([scen], args.out, workers=args.workers, n_sim_override=args.reps) else 0


if __name__ == "__main__":
    raise SystemExit(main())
