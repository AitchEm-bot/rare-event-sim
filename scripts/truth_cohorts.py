#!/usr/bin/env python
"""Resolution of the 'truth' (DECISIONS D14, item 6).

The main analysis scores every replicate's final model on ONE large test cohort per scenario, so that
cohort's own sampling error is shared by all replicates. Here the final models of the first 100
replicates of each core K are scored on the main test cohort (j = 0) and on four further independent
test cohorts (j = 1..4, own seed branches). The SD across cohorts, for a fixed model, is the resolution
of a single test cohort.

    python scripts/truth_cohorts.py --workers 2 [--reps 100]
    python scripts/truth_cohorts.py --summarise
"""
from __future__ import annotations

import argparse
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C                      # noqa: E402
from restest import generator as gen                  # noqa: E402
from restest import metrics as M                      # noqa: E402
from restest import monitoring as MON                 # noqa: E402
from restest.data import TEST_PID_OFFSET, TEST_SPAWN_KEY, dev_cohort, make_bundle, test_bundle   # noqa: E402
from restest.grid import _init_worker, _single_thread_env, keep_awake   # noqa: E402
from restest.methods import get                       # noqa: E402
from restest.runner import write_atomic               # noqa: E402

OUT = ROOT / "results" / "truth_cohorts"
MAIN_CACHE = ROOT / "results" / "full" / "cache"
CORE = ["core_K5", "core_K10", "core_K20", "core_K40"]
METHODS = ["calendar", "lr", "lgbm", "cusum", "hybrid", "rcv"]
N_COHORTS = 5
H = 30


def extra_test(cfg: dict, j: int):
    """Test bundle j (j = 0: the main analysis's cached cohort)."""
    if j == 0:
        b = test_bundle(cfg, MAIN_CACHE)
        b.cfg = cfg
        return b
    path = OUT / "cache" / f"{cfg['scenario']['name']}_test{j}.joblib"
    if path.exists():
        return joblib.load(path)
    c, tc = cfg["cohort"], cfg["test_cohort"]
    ss = np.random.SeedSequence(int(cfg["seed"]), spawn_key=(TEST_SPAWN_KEY + j,))
    coh = gen.generate_cohort(cfg, ss, int(tc["n_patients"]), prevalence=int(c["n_events"]) / int(c["n_patients"]),
                              max_events_kept=int(tc["max_events_kept"]),
                              max_nonevents_kept=int(tc["max_nonevents_kept"]),
                              pid_offset=TEST_PID_OFFSET * (j + 1))
    b = make_bundle(coh, cfg, [H])
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    joblib.dump(b, tmp, compress=0)
    tmp.replace(path)
    return b


def run_rep(cfg: dict, rep: int, tests: list) -> pd.DataFrame:
    rng = np.random.default_rng(np.random.SeedSequence(int(cfg["seed"]), spawn_key=(int(rep), 15)))
    dev = make_bundle(dev_cohort(cfg, rep), cfg, [H])
    n = dev.cohort.n
    target = float(cfg["analysis"]["fa_target_per_year"])
    recs = []
    for name in METHODS:
        m = get(name)
        st = m.fit(dev, H, np.arange(len(dev.lm[H])), np.ones(n, bool), rng)
        if m.monitors:
            if name == "cusum":
                thr = st["h"]
            elif name == "rcv":
                thr = st["fixed"]
            else:                                       # a fixed monitor: threshold from in-sample scores
                thr = MON.calibrate_threshold(dev.cohort, m.check_scores(st, dev), target, cfg)
        for j, tb in enumerate(tests):
            inst = tb.lm[H]
            s = m.predict_lm(st, tb, H)
            row = {"auroc": M.auroc(inst.label, s, inst.weight), "auprc": M.auprc(inst.label, s, inst.weight),
                   "auroc_ts": M.auroc_strat(inst.label, s, inst.t, inst.weight)}
            if m.monitors:
                if name == "cusum":
                    al = m.alarms(st, tb, thr)
                else:
                    cs_ = m.check_scores(st, tb)
                    al = np.where(np.isfinite(cs_), cs_ > thr, False)
                e = MON.evaluate(tb.cohort, al, MON.episode_starts(tb.cohort, al, m.mode), "true", cfg)
                row["sens"] = e["sens"]
                row["burden_py"] = e["burden_py"]
            for k, v in row.items():
                recs.append({"method": name, "cohort": j, "metric": k, "value": float(v)})
            tb.extra.pop("cusum_cache", None)
        if name == "cusum" or name == "rcv":
            app = M.auroc(dev.lm[H].label, m.predict_lm(st, dev, H))
            recs.append({"method": name, "cohort": -1, "metric": "auroc", "value": float(app)})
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
            _CACHE[name] = [extra_test(cfg, j) for j in range(N_COHORTS)]
        df = run_rep(cfg, rep, _CACHE[name])
        write_atomic(df, OUT / "raw" / name / f"rep_{rep:04d}.parquet")
        return name, rep, time.perf_counter() - t, None
    except Exception:
        return cfg["scenario"]["name"], rep, time.perf_counter() - t, traceback.format_exc()


def _build(cfg, j):
    t = time.perf_counter()
    extra_test(cfg, j)
    return cfg["scenario"]["name"], j, time.perf_counter() - t


def run_all(workers: int, reps: int):
    base = C.load_base()
    cfgs = [C.scenario_config(s, base) for s in C.load_grid() if s["name"] in CORE]
    log_path = OUT / "logs" / "progress.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)

    def log(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(log_path, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")

    keep_awake(True)
    _single_thread_env()
    failed = 0
    try:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as ex:
            for fu in as_completed([ex.submit(_build, c, j) for c in cfgs for j in range(1, N_COHORTS)]):
                name, j, sec = fu.result()
                log(f"test cohort {name} #{j}: {sec:.1f}s")
        jobs = [(c, r) for c in cfgs for r in range(1, reps + 1)
                if not (OUT / "raw" / c["scenario"]["name"] / f"rep_{r:04d}.parquet").exists()]
        log(f"{len(jobs)} jobs with {workers} workers")
        t0 = time.perf_counter()
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as ex:
            done = 0
            for fu in as_completed([ex.submit(_job, c, r) for c, r in jobs]):
                name, rep, sec, err = fu.result()
                done += 1
                if err:
                    failed += 1
                    log(f"FAILED {name} rep {rep}: {err.splitlines()[-1]}")
                    (OUT / "logs" / f"fail_{name}_{rep}.txt").write_text(err, encoding="utf-8")
                if done % 20 == 0 or done == len(jobs):
                    el = time.perf_counter() - t0
                    log(f"progress {done}/{len(jobs)} ({failed} failed) elapsed {el / 3600:.2f}h "
                        f"eta {el / done * (len(jobs) - done) / 3600:.2f}h")
    finally:
        keep_awake(False)
    return failed


def summarise() -> pd.DataFrame:
    df = pd.concat([pd.read_parquet(f) for f in sorted((OUT / "raw").rglob("rep_*.parquet"))], ignore_index=True)
    t = df[df.cohort >= 0]
    per = t.groupby(["scenario", "method", "metric", "rep"])["value"].agg(["std", "mean"]).reset_index()
    out = per.groupby(["scenario", "method", "metric"]).agg(
        n_reps=("std", "size"), sd_across_cohorts=("std", "mean"),
        mean_true=("mean", "mean")).reset_index()
    # cohort 0 (main) minus the mean over the five cohorts, averaged over replicates
    c0 = t[t.cohort == 0].set_index(["scenario", "method", "metric", "rep"])["value"]
    mean5 = t.groupby(["scenario", "method", "metric", "rep"])["value"].mean()
    dev0 = (c0 - mean5).groupby(level=[0, 1, 2]).mean().rename("main_minus_mean5")
    out = out.merge(dev0.reset_index(), on=["scenario", "method", "metric"])
    # label-free methods: apparent minus truth on each cohort (expected 0 up to dev-cohort noise)
    app = df[df.cohort == -1].set_index(["scenario", "method", "rep"])["value"]
    for j in range(N_COHORTS):
        tj = t[(t.cohort == j) & (t.metric == "auroc")].set_index(["scenario", "method", "rep"])["value"]
        d = (app - tj).dropna().groupby(level=[0, 1]).mean()
        out = out.merge(d.rename(f"app_minus_true_c{j}").reset_index().assign(metric="auroc"),
                        on=["scenario", "method", "metric"], how="left")
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "tables" / "truth_resolution.csv", index=False, float_format="%.5f")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--summarise", action="store_true")
    args = ap.parse_args()
    if args.summarise:
        with pd.option_context("display.width", 250, "display.max_rows", 500):
            print(summarise().round(4).to_string(index=False))
        return 0
    return 1 if run_all(args.workers, args.reps) else 0


if __name__ == "__main__":
    raise SystemExit(main())
