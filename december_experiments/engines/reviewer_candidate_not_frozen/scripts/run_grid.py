#!/usr/bin/env python
"""Run the FULL grid (configs/grid.yaml), or the pilot (configs/pilot.yaml), in parallel.

    python scripts/run_grid.py                         # all 50 scenarios -> results/full
    python scripts/run_grid.py --pilot                 # 3 scenarios x 50 reps -> results/pilot
    python scripts/run_grid.py --only core_K5 core_K40 --reps 20 --out results/try

Resumable: replicate files that already exist are skipped. Progress is logged to
<out>/logs/grid_progress.log. The machine is kept awake while the grid runs (Windows).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C       # noqa: E402
from restest.grid import run_grid     # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grid", type=Path, default=ROOT / "configs" / "grid.yaml")
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--only", nargs="*", default=None, help="subset of scenario names")
    ap.add_argument("--reps", type=int, default=None, help="override n_sim for every scenario")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    scen = C.load_grid(args.grid)
    out = args.out or ROOT / "results" / "full"
    reps = args.reps
    if args.pilot:
        p = C.load_yaml(ROOT / "configs" / "pilot.yaml")
        keep = set(p["scenarios"])
        scen = [s for s in scen if s["name"] in keep]
        reps = reps or int(p["n_sim"])
        out = args.out or ROOT / p["results_dir"]
    if args.only:
        keep = set(args.only)
        missing = keep - {s["name"] for s in scen}
        if missing:
            ap.error(f"unknown scenarios: {sorted(missing)}")
        scen = [s for s in scen if s["name"] in keep]
    failed = run_grid(scen, out, workers=args.workers, n_sim_override=reps)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
