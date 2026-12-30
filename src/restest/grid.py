"""Parallel, resumable execution of many scenarios (the full grid).

* Test cohorts are built once per scenario (cached to results/<run>/cache/).
* Replicate jobs run in a process pool; each writes its own parquet, so an interrupted
  run resumes by skipping files that exist.
* On Windows, the system is kept awake (not the display) while the grid runs; the
  request is released automatically when the process exits.
"""
from __future__ import annotations

import json
import os
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from . import config as C
from .runner import rep_path, run_replicate, write_atomic

_WORKER_CACHE: dict = {}


def keep_awake(on: bool = True):
    if sys.platform != "win32":
        return
    try:
        import ctypes
        ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
        flags = ES_CONTINUOUS | (ES_SYSTEM_REQUIRED if on else 0)
        ctypes.windll.kernel32.SetThreadExecutionState(flags)
    except Exception:
        pass


THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")


def _single_thread_env():
    """Set before the pool starts: spawned workers import numpy with these already in place."""
    for var in THREAD_VARS:
        os.environ[var] = "1"


def _init_worker():
    # numpy/OpenBLAS may already be initialised when the initializer runs (Windows spawn
    # imports this module first), so also cap the live thread pools.
    _single_thread_env()
    try:
        from threadpoolctl import threadpool_limits
        _init_worker.limits = threadpool_limits(1)
    except Exception:
        pass


def _test_for(cfg, cache_dir):
    from .data import test_bundle
    name = cfg["scenario"]["name"]
    if name not in _WORKER_CACHE:
        if len(_WORKER_CACHE) >= 2:          # keep memory bounded
            _WORKER_CACHE.pop(next(iter(_WORKER_CACHE)))
        _WORKER_CACHE[name] = test_bundle(cfg, cache_dir)
    return _WORKER_CACHE[name]


def _rep_job(cfg, rep, out_dir, cache_dir):
    t = time.perf_counter()
    try:
        df = run_replicate(cfg, rep, _test_for(cfg, cache_dir))
        write_atomic(df, rep_path(out_dir, cfg["scenario"]["name"], rep))
        return cfg["scenario"]["name"], rep, time.perf_counter() - t, None
    except Exception:
        return cfg["scenario"]["name"], rep, time.perf_counter() - t, traceback.format_exc()


def _cache_job(cfg, cache_dir):
    from .data import test_bundle
    t = time.perf_counter()
    b = test_bundle(cfg, cache_dir)
    return cfg["scenario"]["name"], time.perf_counter() - t, b.extra.get("oracle"), b.extra.get("fidelity")


def run_grid(scenarios: list[dict], out_dir: Path, workers: int = 14, n_sim_override: int | None = None,
             log_path: Path | None = None):
    out_dir = Path(out_dir)
    cache_dir = out_dir / "cache"
    log_path = log_path or out_dir / "logs" / "grid_progress.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    base = C.load_base()
    cfgs = [C.scenario_config(s, base) for s in scenarios]

    def log(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(log_path, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")

    keep_awake(True)
    _single_thread_env()
    try:
        # 1. test cohorts (parallel across scenarios)
        meta_dir = out_dir / "scenario_meta"
        meta_dir.mkdir(parents=True, exist_ok=True)
        todo = [c for c in cfgs if not (cache_dir / f"{c['scenario']['name']}_test.joblib").exists()
                or not (meta_dir / f"{c['scenario']['name']}.json").exists()]
        if todo:
            log(f"building {len(todo)} test cohorts")
            with ProcessPoolExecutor(max_workers=min(workers, len(todo)), initializer=_init_worker) as ex:
                futs = [ex.submit(_cache_job, c, cache_dir) for c in todo]
                for fu in as_completed(futs):
                    name, sec, oracle, fid = fu.result()
                    cfg = next(c for c in cfgs if c["scenario"]["name"] == name)
                    (meta_dir / f"{name}.json").write_text(json.dumps(
                        {"scenario": cfg["scenario"], "config_digest": C.config_digest(cfg),
                         "oracle": oracle, "fidelity": fid}, indent=1, default=float), encoding="utf-8")
                    log(f"test cohort {name}: {sec:.1f}s; oracle {oracle}")
        # 2. replicate jobs
        jobs = []
        for c in cfgs:
            n = n_sim_override or c["scenario"]["n_sim"]
            for rep in range(1, n + 1):
                if not rep_path(out_dir, c["scenario"]["name"], rep).exists():
                    jobs.append((c, rep))
        total = len(jobs)
        log(f"{total} replicate jobs to run with {workers} workers")
        if not total:
            return 0
        done, failed, t0 = 0, 0, time.perf_counter()
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as ex:
            futs = [ex.submit(_rep_job, c, rep, out_dir, cache_dir) for c, rep in jobs]
            for fu in as_completed(futs):
                name, rep, sec, err = fu.result()
                done += 1
                if err:
                    failed += 1
                    log(f"FAILED {name} rep {rep}: {err.splitlines()[-1]}")
                    (out_dir / "logs" / f"fail_{name}_{rep}.txt").write_text(err, encoding="utf-8")
                if done % 25 == 0 or done == total:
                    el = time.perf_counter() - t0
                    eta = el / done * (total - done)
                    log(f"progress {done}/{total} ({failed} failed) elapsed {el/3600:.2f}h eta {eta/3600:.2f}h "
                        f"last {name} rep {rep} {sec:.1f}s")
        return failed
    finally:
        keep_awake(False)
