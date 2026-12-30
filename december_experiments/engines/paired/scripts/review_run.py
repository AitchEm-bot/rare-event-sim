#!/usr/bin/env python
"""Review run (DECISIONS D14): new simulations answering the independent review of 14 Oct 2026.

Per replicate (development cohorts use the main analysis's seeds, so core replicates reproduce every
published number exactly; tests/check in scripts/review_report.py):
  1. the main pipeline (runner.run_replicate), which now also records the time-stratified AUROC
     ('auroc_ts': concordance within landmark day) and two monitoring summaries ('lead0_mean': mean
     warning days over all events, undetected = 0; 'alarm_draws_py': alarmed draws per patient-year)
  2. the main monitors (LR, LightGBM, hybrid, CUSUM, RCV) under a common refractory episode rule
     (a patient's alarms <= 30 days apart form one episode) at the target burden ('refr30@0.5'),
     calibrated without labels as in DECISIONS D13
  3. twelve supervised detectors (src/restest/detectors.py), on their own random stream (spawn key 14)

Scenarios: configs/grid_review.yaml. Output: results/review/raw/<scenario>/rep_XXXX.parquet.

    python scripts/review_run.py --workers 14
    python scripts/review_run.py --try-one core_K20 [--rep 1]
"""
from __future__ import annotations

import argparse
import json
import shutil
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
from restest import detectors as D                    # noqa: E402
from restest import monitoring as MON                 # noqa: E402
from restest.data import test_bundle                  # noqa: E402
from restest.evaluation import MON_KEYS               # noqa: E402
from restest.grid import _init_worker, _single_thread_env, keep_awake   # noqa: E402
from restest.methods import get                       # noqa: E402
from restest.models import patient_folds              # noqa: E402
from restest.runner import run_replicate, write_atomic   # noqa: E402

OUT = ROOT / "results" / "review"
GRID = ROOT / "configs" / "grid_review.yaml"
MAIN_CACHE = ROOT / "results" / "full" / "cache"
REFR = "refractory30"
MAIN_MONITORS = ["lr", "lgbm", "hybrid", "cusum", "rcv"]


def calibrate_h(dev, st, target, mode, cfg, lo=0.0, hi=60.0, iters=40):
    """Smallest CUSUM limit h whose development alarm burden (episodes of `mode`) is <= target."""
    def rate(h):
        return MON.burden_rate(dev.cohort, cs.run(dev.cohort, st["sigma"], st["k"], h, st["nb"]).alarm, mode, cfg)
    if rate(hi) > target:
        return hi
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) <= target:
            hi = mid
        else:
            lo = mid
    return hi


def refractory_records(cfg, dev, test, arts) -> list[dict]:
    """Main monitors under the common refractory episode rule, at the target burden."""
    target = float(cfg["analysis"]["fa_target_per_year"])
    H = int(cfg["analysis"]["primary_horizon"])
    recs = []
    for name in MAIN_MONITORS:
        m, art = get(name), arts[name]
        st = art["st_all"]
        if name == "cusum":
            al = m.alarms(st, test, calibrate_h(dev, st, target, REFR, cfg))
        else:
            cal = art["oof_ck"] if name in ("lr", "lgbm", "hybrid") else m.check_scores(st, dev)
            thr = MON.calibrate_threshold(dev.cohort, cal, target, cfg, mode=REFR)
            s = m.check_scores(st, test)
            al = np.where(np.isfinite(s), s > thr, False)
        starts = MON.episode_starts(test.cohort, al, REFR)
        e, es = (MON.evaluate(test.cohort, al, starts, kind, cfg) for kind in ("true", "study"))
        for key in MON_KEYS:
            recs.append({"horizon": H, "method": name, "strategy": f"refr30@{target:g}", "metric": key,
                         "value": float(e[key]), "true": np.nan, "true_alt": float(es[key]),
                         "ci_lo": np.nan, "ci_hi": np.nan})
    test.extra.pop("cusum_cache", None)
    return recs


def run_rep(cfg: dict, rep: int, test) -> pd.DataFrame:
    t0 = time.perf_counter()
    arts: dict = {}
    main = run_replicate(cfg, rep, test, keep=arts)
    dev = arts.pop("_dev")
    recs = refractory_records(cfg, dev, test, arts)
    rng = np.random.default_rng(np.random.SeedSequence(int(cfg["seed"]), spawn_key=(int(rep), 14)))
    fold_pat = patient_folds(np.arange(dev.cohort.n), dev.cohort.event, int(cfg["validation"]["outer_folds"]), rng)
    H = int(cfg["analysis"]["primary_horizon"])
    for det in D.ALL:
        t = time.perf_counter()
        recs += D.detector_records(det, dev, test, cfg, fold_pat, rng)
        recs.append({"horizon": H, "method": det.name, "strategy": "_timing", "metric": "seconds",
                     "value": time.perf_counter() - t})
    recs.append({"horizon": H, "method": "_meta", "strategy": "_timing", "metric": "seconds_review_total",
                 "value": time.perf_counter() - t0})
    extra = pd.DataFrame.from_records(recs)
    extra.insert(0, "rep", int(rep))
    extra.insert(0, "scenario", cfg["scenario"]["name"])
    return pd.concat([main, extra], ignore_index=True)


_CACHE: dict = {}


def _test_for(cfg, out):
    name = (str(out), cfg["scenario"]["name"])
    if name not in _CACHE:
        if len(_CACHE) >= 2:
            _CACHE.pop(next(iter(_CACHE)))
        b = test_bundle(cfg, out / "cache")
        b.cfg = cfg
        _CACHE[name] = b
    return _CACHE[name]


def _job(cfg, rep, out):
    t = time.perf_counter()
    try:
        df = run_rep(cfg, rep, _test_for(cfg, out))
        write_atomic(df, out / "raw" / cfg["scenario"]["name"] / f"rep_{rep:04d}.parquet")
        return cfg["scenario"]["name"], rep, time.perf_counter() - t, None
    except Exception:
        return cfg["scenario"]["name"], rep, time.perf_counter() - t, traceback.format_exc()


def _cache_job(cfg, out):
    t = time.perf_counter()
    b = test_bundle(cfg, out / "cache")
    return cfg["scenario"]["name"], time.perf_counter() - t, b.extra.get("oracle"), b.extra.get("fidelity"), b.cohort.meta


def scenario_cfgs(only=None):
    base = C.load_base()
    scen = C.load_grid(GRID)
    if only:
        scen = [s for s in scen if s["name"] in set(only)]
    return [C.scenario_config(s, base) for s in scen]


def run_all(workers: int, only=None, reps=None, out=OUT, main_cache=MAIN_CACHE):
    out, main_cache = Path(out), Path(main_cache)
    cfgs = scenario_cfgs(only)
    log_path = out / "logs" / "progress.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    meta_dir = out / "scenario_meta"
    meta_dir.mkdir(parents=True, exist_ok=True)
    (out / "cache").mkdir(parents=True, exist_ok=True)

    def log(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(log_path, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")

    # main-analysis scenarios whose generator settings are unchanged reuse their cached test cohorts
    main_names = {s["name"] for s in C.load_grid()}
    for c in cfgs:
        name = c["scenario"]["name"]
        src, dst = main_cache / f"{name}_test.joblib", out / "cache" / f"{name}_test.joblib"
        if name in main_names and src.exists() and not dst.exists():
            shutil.copy2(src, dst)
            log(f"reused main-analysis test cohort {name}")
    keep_awake(True)
    _single_thread_env()
    try:
        todo = [c for c in cfgs if not (meta_dir / f"{c['scenario']['name']}.json").exists()]
        if todo:
            log(f"building/loading {len(todo)} test cohorts")
            with ProcessPoolExecutor(max_workers=min(workers, len(todo)), initializer=_init_worker) as ex:
                for fu in as_completed([ex.submit(_cache_job, c, out) for c in todo]):
                    name, sec, oracle, fid, meta = fu.result()
                    cfg = next(c for c in cfgs if c["scenario"]["name"] == name)
                    (meta_dir / f"{name}.json").write_text(json.dumps(
                        {"scenario": cfg["scenario"], "config_digest": C.config_digest(cfg), "oracle": oracle,
                         "fidelity": fid, "meta": meta}, indent=1, default=float), encoding="utf-8")
                    log(f"test cohort {name}: {sec:.1f}s")
        jobs = []
        for c in cfgs:
            n = reps or c["scenario"]["n_sim"]
            for rep in range(1, n + 1):
                if not (out / "raw" / c["scenario"]["name"] / f"rep_{rep:04d}.parquet").exists():
                    jobs.append((c, rep))
        # interleave scenarios so partial results cover every scenario early
        jobs.sort(key=lambda j: (j[1], j[0]["scenario"]["name"]))
        log(f"{len(jobs)} replicate jobs with {workers} workers")
        done = failed = 0
        t0 = time.perf_counter()
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as ex:
            futs = [ex.submit(_job, c, rep, out) for c, rep in jobs]
            for fu in as_completed(futs):
                name, rep, sec, err = fu.result()
                done += 1
                if err:
                    failed += 1
                    log(f"FAILED {name} rep {rep}: {err.splitlines()[-1]}")
                    (out / "logs" / f"fail_{name}_{rep}.txt").write_text(err, encoding="utf-8")
                if done % 50 == 0 or done == len(jobs):
                    el = time.perf_counter() - t0
                    log(f"progress {done}/{len(jobs)} ({failed} failed) elapsed {el / 3600:.2f}h "
                        f"eta {el / done * (len(jobs) - done) / 3600:.2f}h last {name} rep {rep} {sec:.0f}s")
    finally:
        keep_awake(False)
    return failed


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--reps", type=int, default=None, help="override n_sim for every scenario")
    ap.add_argument("--out", type=Path, default=OUT, help="separate output folder for reduced runs")
    ap.add_argument("--main-cache", type=Path, default=MAIN_CACHE, help="main reference-cohort cache")
    ap.add_argument("--try-one", default=None, metavar="SCENARIO", help="time one replicate serially")
    ap.add_argument("--rep", type=int, default=1)
    args = ap.parse_args()
    if (args.reps is not None or args.try_one or args.only) and args.out.resolve() == OUT.resolve():
        ap.error("reduced runs require a separate --out directory")
    if args.reps is not None and args.reps < 1:
        ap.error("--reps must be positive")
    if args.try_one:
        cfg = scenario_cfgs([args.try_one])[0]
        src = args.main_cache / f"{args.try_one}_test.joblib"
        test = test_bundle(cfg, args.main_cache if src.exists() else args.out / "cache")
        test.cfg = cfg
        t = time.perf_counter()
        df = run_rep(cfg, args.rep, test)
        print(f"one replicate: {time.perf_counter() - t:.1f}s, {len(df)} records")
        tm = df[df.strategy == "_timing"].set_index("method")["value"].round(1)
        print(tm.to_string())
        x = df[(df.metric == "sens") & df.strategy.isin(["mon_true", "refr30@0.5"])]
        print(x.pivot_table(index="method", columns="strategy", values="value").round(3).to_string())
        y = df[(df.metric == "det_auroc")]
        print(y.pivot_table(index="method", columns="strategy", values="value").round(3).to_string())
        z = df[(df.metric.isin(["auroc", "auroc_ts"])) & (df.horizon == 30) & df.strategy.isin(["true", "cv", "apparent"])]
        print(z.pivot_table(index="method", columns=["metric", "strategy"], values="value").round(3).to_string())
        return 0
    return 1 if run_all(args.workers, args.only, args.reps, args.out, args.main_cache) else 0


if __name__ == "__main__":
    raise SystemExit(main())
