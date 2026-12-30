"""One replicate end to end, and serial/parallel scenario execution with resumable outputs.

Each replicate writes results/<run>/raw/<scenario>/rep_XXXX.parquet (long-format records).
A replicate is reproducible from (config, rep): development cohorts use SeedSequence
(seed, spawn_key=(rep,)) shared across scenarios (common random numbers); the scenario's
test cohort uses an independent branch (data.TEST_SPAWN_KEY).
"""
from __future__ import annotations

import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .data import Bundle, dev_cohort, make_bundle, replicate_seedseq, test_bundle
from .evaluation import landmark_eval, monitoring_eval
from .methods import get


def run_replicate(cfg: dict, rep: int, test: Bundle, keep: dict | None = None) -> pd.DataFrame:
    """keep (optional dict): receives the development bundle ('_dev') and, per monitoring method, the
    primary-horizon artefacts of landmark_eval (fitted final model, out-of-fold check scores)."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(replicate_seedseq(cfg, rep).spawn(2)[1])
    dev = make_bundle(dev_cohort(cfg, rep), cfg)
    if dev.cohort.n_events != int(cfg["cohort"]["n_events"]):
        raise AssertionError("development cohort does not have exactly K events")
    primary = int(cfg["analysis"]["primary_horizon"])
    recs, timing = [], {}
    for H in cfg["analysis"]["horizons"]:
        for name in cfg["methods"]:
            tm = time.perf_counter()
            m = get(name)
            r, art = landmark_eval(m, dev, test, int(H), cfg, rng, primary=(int(H) == primary))
            recs += r
            if int(H) == primary and m.monitors:
                recs += monitoring_eval(m, dev, test, int(H), cfg, art, rng)
                if keep is not None:
                    keep[name] = art
            timing[name] = timing.get(name, 0.0) + time.perf_counter() - tm
    test.extra.pop("cusum_cache", None)
    if keep is not None:
        keep["_dev"] = dev
    for H, inst in dev.lm.items():
        recs.append({"horizon": int(H), "method": "_meta", "strategy": "dev", "metric": "n_pos_instances",
                     "value": float(inst.label.sum())})
        recs.append({"horizon": int(H), "method": "_meta", "strategy": "dev", "metric": "n_instances",
                     "value": float(len(inst))})
    for name, sec in timing.items():
        recs.append({"horizon": primary, "method": name, "strategy": "_timing", "metric": "seconds",
                     "value": float(sec)})
    recs.append({"horizon": primary, "method": "_meta", "strategy": "_timing", "metric": "seconds_total",
                 "value": float(time.perf_counter() - t0)})
    df = pd.DataFrame.from_records(recs)
    df.insert(0, "rep", int(rep))
    df.insert(0, "scenario", cfg["scenario"]["name"])
    return df


def rep_path(out_dir: Path, scenario: str, rep: int) -> Path:
    return Path(out_dir) / "raw" / scenario / f"rep_{rep:04d}.parquet"


def write_atomic(df: pd.DataFrame, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def run_scenario_serial(cfg: dict, reps, out_dir: Path, cache_dir: Path | None = None,
                        overwrite: bool = False, log=print) -> list[Path]:
    """Run replicates in this process (used by tests and the single-scenario CLI)."""
    test = test_bundle(cfg, cache_dir)
    written = []
    for rep in reps:
        path = rep_path(out_dir, cfg["scenario"]["name"], rep)
        if path.exists() and not overwrite:
            written.append(path)
            continue
        t = time.perf_counter()
        df = run_replicate(cfg, rep, test)
        write_atomic(df, path)
        written.append(path)
        log(f"{cfg['scenario']['name']} rep {rep}: {len(df)} records, {time.perf_counter() - t:.1f}s")
    return written
