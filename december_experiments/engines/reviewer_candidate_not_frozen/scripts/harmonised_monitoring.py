#!/usr/bin/env python
"""Sensitivity analysis: the monitoring comparison under harmonised alarm-episode rules (DECISIONS D13).

In the main analysis the reset CUSUM counts every alarm as an episode, while score-threshold methods
merge consecutive alarmed draws into one episode. Here every method is re-scored, at the same total
alarm burden (calibrated without labels on development data), under three rules:

  native  the main-analysis rules (CUSUM: reset alarms, 'each'; score methods: 'run')       - check
  run     every method, CUSUM included (its non-reset statistic S as the score), alarms when its
          score exceeds a threshold; consecutive alarmed draws form one episode
  refr30  every method keeps its own alarm mechanism; a patient's alarms separated by <= 30 days
          form one episode (a clinician who has just investigated does not open a new episode)

Score methods take thresholds from out-of-fold scores (as in the main analysis); the label-free CUSUM
and RCV rule are calibrated on all development patients (no labels are involved). The RCV rule is
calibrated to the target burden here (in the main analysis its fixed clinical threshold was used).

    python scripts/harmonised_monitoring.py --workers 14 [--arm-reps 100]
    python scripts/harmonised_monitoring.py --summarise
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C                      # noqa: E402
from restest import cusum as cs                       # noqa: E402
from restest import monitoring as MON                 # noqa: E402
from restest.data import dev_cohort, make_bundle, test_bundle   # noqa: E402
from restest.grid import _init_worker, _single_thread_env, keep_awake   # noqa: E402
from restest.methods import get                       # noqa: E402
from restest.models import patient_folds              # noqa: E402
from restest.runner import write_atomic               # noqa: E402

OUT = ROOT / "results" / "harmonised"
CACHE = ROOT / "results" / "full" / "cache"
METHODS = ["lr", "lgbm", "hybrid", "cusum", "rcv"]
TARGETS = [0.1, 0.25, 0.5, 1.0]
VARIANTS = {"native": None, "run": "run", "refr30": "refractory30"}
KEYS = ["sens", "fa_py", "lead", "burden_py"]


def calibrate_h(dev, st, target, mode, cfg, lo=0.0, hi=60.0, iters=40):
    """Smallest CUSUM limit h whose development alarm burden (episodes of `mode`) is <= target."""
    def rate(h):
        al = cs.run(dev.cohort, st["sigma"], st["k"], h, st["nb"]).alarm
        return MON.burden_rate(dev.cohort, al, mode, cfg)
    if rate(hi) > target:
        return hi
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) <= target:
            hi = mid
        else:
            lo = mid
    return hi


def run_rep(cfg: dict, rep: int, test) -> pd.DataFrame:
    rng = np.random.default_rng(np.random.SeedSequence(int(cfg["seed"]), spawn_key=(int(rep), 13)))
    dev = make_bundle(dev_cohort(cfg, rep), cfg)
    H = int(cfg["analysis"]["primary_horizon"])
    inst = dev.lm[H]
    n = dev.cohort.n
    fold_pat = patient_folds(np.arange(n), dev.cohort.event, int(cfg["validation"]["outer_folds"]), rng)
    recs = []
    for name in METHODS:
        m = get(name)
        st_all = m.fit(dev, H, np.arange(len(inst)), np.ones(n, bool), rng)
        if name in ("lr", "lgbm", "hybrid"):
            cal = np.full(len(dev.cohort.d_pat), np.nan)          # out-of-fold check scores
            for f in range(int(fold_pat.max()) + 1):
                te = fold_pat == f
                st = m.fit(dev, H, np.flatnonzero(~te[inst.pat]), ~te, rng)
                draws = te[dev.cohort.d_pat]
                cal[draws] = m.check_scores(st, dev)[draws]
        else:
            cal = m.check_scores(st_all, dev)                     # label-free: in-sample is legitimate
        s_test = m.check_scores(st_all, test)
        for variant, mode in VARIANTS.items():
            for tgt in TARGETS:
                if name == "cusum" and variant != "run":
                    ep = "each" if variant == "native" else mode
                    h = calibrate_h(dev, st_all, tgt, ep, cfg)
                    al = m.alarms(st_all, test, h)
                else:
                    ep = mode or "run"
                    thr = MON.calibrate_threshold(dev.cohort, cal, tgt, cfg, mode=ep)
                    al = np.where(np.isfinite(s_test), s_test > thr, False)
                starts = MON.episode_starts(test.cohort, al, ep)
                e_true = MON.evaluate(test.cohort, al, starts, "true", cfg)
                e_study = MON.evaluate(test.cohort, al, starts, "study", cfg)
                for k in KEYS:
                    recs.append({"horizon": H, "method": name, "strategy": f"{variant}@{tgt:g}", "metric": k,
                                 "value": float(e_true[k]), "true": np.nan, "true_alt": float(e_study[k]),
                                 "ci_lo": np.nan, "ci_hi": np.nan})
        test.extra.pop("cusum_cache", None)
        dev.extra.pop("cusum_cache", None)
    df = pd.DataFrame.from_records(recs)
    df.insert(0, "rep", int(rep))
    df.insert(0, "scenario", cfg["scenario"]["name"])
    return df


_CACHE: dict = {}


def _job(cfg, rep):
    t = time.perf_counter()
    try:
        name = cfg["scenario"]["name"]
        if name not in _CACHE:
            _CACHE.clear()
            _CACHE[name] = test_bundle(cfg, CACHE)
        df = run_rep(cfg, rep, _CACHE[name])
        write_atomic(df, OUT / "raw" / name / f"rep_{rep:04d}.parquet")
        return name, rep, time.perf_counter() - t, None
    except Exception:
        return cfg["scenario"]["name"], rep, time.perf_counter() - t, traceback.format_exc()


def run_all(workers: int, arm_reps: int):
    base = C.load_base()
    cfgs = [C.scenario_config(s, base) for s in C.load_grid()]
    jobs = []
    for c in cfgs:
        n = c["scenario"]["n_sim"] if c["scenario"]["block"] == "core" else min(arm_reps, c["scenario"]["n_sim"])
        for rep in range(1, n + 1):
            if not (OUT / "raw" / c["scenario"]["name"] / f"rep_{rep:04d}.parquet").exists():
                jobs.append((c, rep))
    log_path = OUT / "logs" / "progress.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)

    def log(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(log_path, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")

    log(f"{len(jobs)} jobs with {workers} workers")
    keep_awake(True)
    _single_thread_env()
    done = failed = 0
    t0 = time.perf_counter()
    try:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as ex:
            futs = [ex.submit(_job, c, rep) for c, rep in jobs]
            for fu in as_completed(futs):
                name, rep, sec, err = fu.result()
                done += 1
                if err:
                    failed += 1
                    log(f"FAILED {name} rep {rep}: {err.splitlines()[-1]}")
                    (OUT / "logs" / f"fail_{name}_{rep}.txt").write_text(err, encoding="utf-8")
                if done % 50 == 0 or done == len(jobs):
                    el = time.perf_counter() - t0
                    log(f"progress {done}/{len(jobs)} ({failed} failed) elapsed {el / 3600:.2f}h "
                        f"eta {el / done * (len(jobs) - done) / 3600:.2f}h")
    finally:
        keep_awake(False)
    return failed


def summarise():
    import pyarrow as pa
    import pyarrow.parquet as pq
    frames = []
    for d in sorted((OUT / "raw").iterdir()):
        files = sorted(d.glob("rep_*.parquet"))
        if files:
            frames.append(pa.concat_tables([pq.read_table(f) for f in files]).to_pandas())
    df = pd.concat(frames, ignore_index=True)
    g = df.groupby(["scenario", "method", "strategy", "metric"])
    s = g.agg(n=("value", "count"), mean=("value", "mean"), sd=("value", "std"), median=("value", "median"),
              mean_study=("true_alt", "mean"), median_study=("true_alt", "median")).reset_index()
    s["mcse"] = s["sd"] / np.sqrt(s["n"])
    # paired CUSUM minus best supervised model (true-window sensitivity), per replicate
    sens = df[df.metric == "sens"].pivot_table(index=["scenario", "strategy", "rep"], columns="method", values="value")
    sens["best_ml"] = sens[["lr", "lgbm", "hybrid"]].max(axis=1)
    sens["diff"] = sens["cusum"] - sens["best_ml"]
    pdiff = sens.groupby(["scenario", "strategy"])["diff"].agg(["count", "mean", "std"]).reset_index()
    pdiff["mcse"] = pdiff["std"] / np.sqrt(pdiff["count"])
    tdir = OUT / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    s.to_csv(tdir / "summary.csv", index=False)
    pdiff.to_csv(tdir / "cusum_minus_best_ml.csv", index=False)
    print(json.dumps({"replicates": int(df.groupby("scenario")["rep"].nunique().sum()),
                      "scenarios": int(df["scenario"].nunique())}))
    return s, pdiff


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--arm-reps", type=int, default=100, help="replicates per non-core scenario")
    ap.add_argument("--summarise", action="store_true")
    ap.add_argument("--try-one", action="store_true", help="time one core_K5 replicate serially")
    args = ap.parse_args()
    if args.summarise:
        summarise()
        return 0
    if args.try_one:
        cfg = C.scenario_config(next(s for s in C.load_grid() if s["name"] == "core_K5"), C.load_base())
        test = test_bundle(cfg, CACHE)
        t = time.perf_counter()
        df = run_rep(cfg, 1, test)
        print(f"one replicate: {time.perf_counter() - t:.1f}s, {len(df)} records")
        x = df[(df.metric == "sens") & df.strategy.str.endswith("@0.5")]
        print(x.pivot_table(index="strategy", columns="method", values="value").round(3))
        y = df[(df.metric == "burden_py") & df.strategy.str.endswith("@0.5")]
        print(y.pivot_table(index="strategy", columns="method", values="value").round(3))
        return 0
    return 1 if run_all(args.workers, args.arm_reps) else 0


if __name__ == "__main__":
    raise SystemExit(main())
