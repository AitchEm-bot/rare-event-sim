#!/usr/bin/env python
"""Utility checks of the synthetic data (PLAN.md §7):

  U1 learnability   methods trained on a LARGE development cohort (N = 20,000, 5% events)
                    approach the full-information oracle on the default test cohort, so
                    small-sample failure reflects data scarcity, not an impossible task.
  U2 known answers  (a) permutation null: supervised models trained on permuted labels score
                    AUROC ~ 0.5 on the test cohort; internal CV recovers ~0.5 while the apparent
                    estimate is optimistic. (b) CUSUM's alarm burden on fresh data matches its
                    calibration target (also reported from the main grid).
  U3 recovery       the robust within-patient SD estimator recovers sigma_w across noise levels.

    python scripts/utility_checks.py [--out results/utility] [--reps 20]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C                         # noqa: E402
from restest import cusum as cs                          # noqa: E402
from restest import data as D                            # noqa: E402
from restest import generator as gen                     # noqa: E402
from restest import metrics as M                         # noqa: E402
from restest import monitoring as MON                    # noqa: E402
from restest.evaluation import cv_oof                    # noqa: E402
from restest.methods import get                          # noqa: E402
from restest.models import patient_folds                 # noqa: E402


def scen(name, overrides, horizons=(14, 30, 60)):
    return C.scenario_config({"name": name, "block": "utility", "n_sim": 1, "horizons": list(horizons),
                              "overrides": overrides}, C.load_base())


def u1_learnability(log):
    cfg = scen("core_K10", {"cohort": {"n_events": 10}})
    test = D.test_bundle(cfg)
    big = gen.generate_cohort(cfg, np.random.SeedSequence(777), 20_000, n_events=1_000)
    dev = D.make_bundle(big, cfg)
    out = {"oracle": {f"h{h}": test.extra["oracle"][f"oracle_auroc_h{h}"] for h in cfg["analysis"]["horizons"]}}
    rng = np.random.default_rng(1)
    for name in cfg["methods"]:
        m = get(name)
        out[name] = {}
        for H in cfg["analysis"]["horizons"]:
            t = time.perf_counter()
            st = m.fit(dev, H, np.arange(len(dev.lm[H])), np.ones(big.n, bool), rng)
            s = m.predict_lm(st, test, H)
            out[name][f"h{H}"] = {"auroc": M.auroc(test.lm[H].label, s, test.lm[H].weight),
                                  "auprc": M.auprc(test.lm[H].label, s, test.lm[H].weight)}
            log(f"U1 {name} H={H}: AUROC {out[name][f'h{H}']['auroc']:.3f} ({time.perf_counter() - t:.1f}s)")
    return out


def u2_permutation(log, reps):
    out = {}
    for K in (5, 20, 40):
        cfg = scen(f"core_K{K}", {"cohort": {"n_events": K}}, horizons=(30,))
        test = D.test_bundle(cfg)
        res = {n: {"test": [], "apparent": [], "cv": []} for n in ("calendar", "lr", "lgbm", "hybrid")}
        for rep in range(1, reps + 1):
            dev = D.make_bundle(D.dev_cohort(cfg, rep), cfg)
            rng = np.random.default_rng(10_000 + rep)
            inst = dev.lm[30]
            inst.label = inst.label[rng.permutation(len(inst))]          # break every feature-label link
            fold_pat = patient_folds(np.arange(dev.cohort.n), dev.cohort.event, 5, rng)
            for name in res:
                m = get(name)
                st = m.fit(dev, 30, np.arange(len(inst)), np.ones(dev.cohort.n, bool), rng)
                res[name]["apparent"].append(M.auroc(inst.label, m.predict_lm(st, dev, 30)))
                res[name]["test"].append(M.auroc(test.lm[30].label, m.predict_lm(st, test, 30), test.lm[30].weight))
                oof, *_ = cv_oof(m, dev, 30, fold_pat, rng)
                res[name]["cv"].append(M.auroc(inst.label, oof))
            dev.extra.clear()
            test.extra.pop("cusum_cache", None)
        out[f"K{K}"] = {n: {k: {"mean": float(np.nanmean(v)), "sd": float(np.nanstd(v, ddof=1)),
                                "mcse": float(np.nanstd(v, ddof=1) / np.sqrt(np.sum(np.isfinite(v))))}
                            for k, v in r.items()} for n, r in res.items()}
        for n, r in out[f"K{K}"].items():
            log(f"U2 K={K} {n}: test {r['test']['mean']:.3f}, apparent {r['apparent']['mean']:.3f}, "
                f"cv {r['cv']['mean']:.3f}")
    return out


def u2b_cusum_burden(log, reps):
    cfg = scen("core_K10", {"cohort": {"n_events": 10}}, horizons=(30,))
    test = D.test_bundle(cfg)
    rates = []
    for rep in range(1, reps + 1):
        dev = D.make_bundle(D.dev_cohort(cfg, rep), cfg)
        st = get("cusum").fit(dev, 30, None, np.ones(dev.cohort.n, bool), None)
        al = cs.run(test.cohort, st["sigma"], st["k"], st["h"]).alarm
        rates.append(MON.burden_rate(test.cohort, al, "each", cfg))
    r = np.array(rates)
    log(f"U2b CUSUM test burden: mean {r.mean():.3f} (target 0.5), SD {r.std(ddof=1):.3f}")
    return {"target": 0.5, "mean": float(r.mean()), "sd": float(r.std(ddof=1)),
            "mcse": float(r.std(ddof=1) / np.sqrt(len(r)))}


def u3_sigma(log):
    out = {}
    for sw in (0.05, 0.07, 0.10):
        cfg = scen(f"sigma{sw}", {"measurement": {"sigma_w": sw}}, horizons=(30,))
        ests = []
        for rep in range(1, 51):
            c = D.dev_cohort(cfg, rep)
            ests.append(cs.sigma_hat(c))
        e = np.array(ests)
        out[str(sw)] = {"mean": float(e.mean()), "sd": float(e.std(ddof=1)), "rel_bias": float(e.mean() / sw - 1)}
        log(f"U3 sigma_w={sw}: sigma_hat mean {e.mean():.4f} (rel. bias {e.mean() / sw - 1:+.3f}), SD {e.std(ddof=1):.4f}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "utility")
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--skip-u1", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    logf = open(args.out / "utility_log.txt", "a", encoding="utf-8")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    res = {"U3_sigma_recovery": u3_sigma(log), "U2b_cusum_burden": u2b_cusum_burden(log, args.reps),
           "U2_permutation_null": u2_permutation(log, args.reps)}
    if not args.skip_u1:
        res["U1_learnability"] = u1_learnability(log)
    (args.out / "utility.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    log("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
