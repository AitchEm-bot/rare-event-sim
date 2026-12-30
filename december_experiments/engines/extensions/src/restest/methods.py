"""The compared methods behind one interface (PLAN.md §4.2).

    fit(dev, H, inst_idx, pat_mask, rng) -> state
        inst_idx : landmark rows of dev.lm[H] used for training (duplicates allowed: bootstrap)
        pat_mask : training patients (for label-free CUSUM estimation)
    predict_lm(state, bundle, H, idx=None) -> score for landmark rows of bundle.lm[H]
    check_scores(state, bundle) -> per-draw score (NaN where not a monitoring draw)
    alarms(state, bundle, threshold) -> per-draw alarm flags (CUSUM: reset recursion)

M0 calendar, M1 lr, M2 lgbm, M3 cusum, M4 hybrid, M5 rcv.
"""
from __future__ import annotations

import numpy as np

from . import cusum as cs
from .data import Bundle
from .models import ConstantModel, SkWrap, _fit, make_lgbm, make_lr, tune_and_fit

CAL_COL = [0]                 # log_t
TAC_COLS = [9, 10]            # tac_cv_90, tac_rel_60


def _paths(b: Bundle, sigma: float, k: float, h, n_b: int):
    cache = b.extra.setdefault("cusum_cache", {})
    key = (round(float(sigma), 12), None if h is None else round(float(h), 12))
    if key not in cache:
        cache[key] = cs.run(b.cohort, sigma, k, h, n_b)
    return cache[key]


def _per_draw(b: Bundle, values: np.ndarray) -> np.ndarray:
    out = np.full(len(b.cohort.d_pat), np.nan)
    out[b.ck.draw_idx] = values
    return out


class Method:
    name = "base"
    probabilistic = False
    monitors = True
    mode = "run"

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        raise NotImplementedError

    def predict_lm(self, state, b, H, idx=None):
        raise NotImplementedError

    def check_scores(self, state, b):
        raise NotImplementedError

    def alarms(self, state, b, threshold):
        s = self.check_scores(state, b)
        return np.where(np.isfinite(s), s > threshold, False)


class Calendar(Method):
    name, probabilistic, monitors = "calendar", True, False

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        inst = dev.lm[H]
        y = inst.label[inst_idx].astype(float)
        if y.sum() == 0 or y.sum() == len(y):
            return {"model": ConstantModel(y.mean())}
        est = make_lr(C=1e4)
        return {"model": SkWrap(_fit(est, inst.X[inst_idx][:, CAL_COL], y, np.ones(len(y))))}

    def predict_lm(self, state, b, H, idx=None):
        X = b.lm[H].X if idx is None else b.lm[H].X[idx]
        return state["model"].predict(X[:, CAL_COL])

    def check_scores(self, state, b):
        return _per_draw(b, state["model"].predict(b.ck.X[:, CAL_COL]))


class LR(Method):
    name, probabilistic = "lr", True

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        inst, mc = dev.lm[H], dev.cfg["models"]["lr"]
        grid = [float(c) for c in mc["C_grid"]]
        model, best = tune_and_fit(lambda C: make_lr(C, int(mc["max_iter"])), grid,
                                   inst.X[inst_idx], inst.label[inst_idx], np.ones(len(inst_idx)),
                                   inst.pat[inst_idx], dev.cohort.event,
                                   int(dev.cfg["validation"]["inner_folds"]), rng)
        return {"model": model, "params": best}

    def predict_lm(self, state, b, H, idx=None):
        X = b.lm[H].X if idx is None else b.lm[H].X[idx]
        return state["model"].predict(X)

    def check_scores(self, state, b):
        return _per_draw(b, state["model"].predict(b.ck.X))


class LGBM(LR):
    name, probabilistic = "lgbm", True

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        inst, mc = dev.lm[H], dev.cfg["models"]["lgbm"]
        seed = int(rng.integers(0, 2**31 - 1))
        model, best = tune_and_fit(lambda p: make_lgbm(p, mc, seed), list(mc["grid"]),
                                   inst.X[inst_idx], inst.label[inst_idx], np.ones(len(inst_idx)),
                                   inst.pat[inst_idx], dev.cohort.event,
                                   int(dev.cfg["validation"]["inner_folds"]), rng)
        return {"model": model, "params": best}


class Cusum(Method):
    name, probabilistic, mode = "cusum", False, "each"

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        a = dev.cfg["analysis"]
        k, nb = float(a["cusum_k"]), int(a["baseline_draws"])
        sigma = cs.sigma_hat(dev.cohort, pat_mask)
        h = cs.calibrate_h(dev.cohort, sigma, k, float(a["fa_target_per_year"]), pat_mask, nb)
        return {"sigma": sigma, "h": h, "k": k, "nb": nb, "pat_mask": pat_mask}

    def predict_lm(self, state, b, H, idx=None):
        inst = b.lm[H]
        p = _paths(b, state["sigma"], state["k"], None, state["nb"])
        end, pat = (inst.end, inst.pat) if idx is None else (inst.end[idx], inst.pat[idx])
        return cs.score_at(p.s, b.cohort, end, pat, fill=0.0)

    def check_scores(self, state, b):
        p = _paths(b, state["sigma"], state["k"], None, state["nb"])
        return _per_draw(b, p.s[b.ck.draw_idx])

    def alarms(self, state, b, threshold):
        return _paths(b, state["sigma"], state["k"], threshold, state["nb"]).alarm.copy()

    def h_for(self, state, dev, target):
        return cs.calibrate_h(dev.cohort, state["sigma"], state["k"], target, state["pat_mask"], state["nb"])


def hybrid_features(b: Bundle, inst, sigma, k, h, nb, window) -> np.ndarray:
    p = _paths(b, sigma, k, h, nb)
    s_t = cs.score_at(p.s, b.cohort, inst.end, inst.pat, 0.0)
    s_max = cs.window_max_score(p.s, b.cohort, inst.end, inst.pat, inst.t, window, 0.0)
    z_t = cs.score_at(p.z, b.cohort, inst.end, inst.pat, 0.0)
    n_al = cs.score_at(p.alarms_cum.astype(float), b.cohort, inst.end, inst.pat, 0.0)
    return np.column_stack([s_t, s_max, z_t, n_al, inst.X[:, CAL_COL + TAC_COLS]])


class Hybrid(Method):
    name, probabilistic = "hybrid", True

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        a = dev.cfg["analysis"]
        cst = Cusum().fit(dev, H, inst_idx, pat_mask, rng)
        inst = dev.lm[H]
        Xh = hybrid_features(dev, inst, cst["sigma"], cst["k"], cst["h"], cst["nb"], int(a["feature_window"]))
        mc = dev.cfg["models"]["lr"]
        grid = [float(c) for c in mc["C_grid"]]
        model, best = tune_and_fit(lambda C: make_lr(C, int(mc["max_iter"])), grid,
                                   Xh[inst_idx], inst.label[inst_idx], np.ones(len(inst_idx)),
                                   inst.pat[inst_idx], dev.cohort.event,
                                   int(dev.cfg["validation"]["inner_folds"]), rng)
        return {**cst, "model": model, "params": best, "window": int(a["feature_window"])}

    def predict_lm(self, state, b, H, idx=None):
        inst = b.lm[H] if idx is None else b.lm[H].subset(idx)
        Xh = hybrid_features(b, inst, state["sigma"], state["k"], state["h"], state["nb"], state["window"])
        return state["model"].predict(Xh)

    def check_scores(self, state, b):
        Xh = hybrid_features(b, b.ck, state["sigma"], state["k"], state["h"], state["nb"], state["window"])
        return _per_draw(b, state["model"].predict(Xh))


class RCV(Method):
    name, probabilistic = "rcv", False

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        a = dev.cfg["analysis"]
        return {"nb": int(a["baseline_draws"]), "fixed": float(np.log(a["rcv_ratio"]))}

    def _scores(self, b, nb):
        cache = b.extra.setdefault("rcv_cache", {})
        if nb not in cache:
            cache[nb] = cs.rcv_scores(b.cohort, nb)
        return cache[nb]

    def predict_lm(self, state, b, H, idx=None):
        inst = b.lm[H]
        end, pat = (inst.end, inst.pat) if idx is None else (inst.end[idx], inst.pat[idx])
        return cs.score_at(self._scores(b, state["nb"]), b.cohort, end, pat, fill=-1.0)

    def check_scores(self, state, b):
        s = self._scores(b, state["nb"])
        out = np.full(len(s), np.nan)
        out[b.ck.draw_idx] = s[b.ck.draw_idx]
        return out


REGISTRY = {m.name: m for m in (Calendar(), LR(), LGBM(), Cusum(), Hybrid(), RCV())}


def get(name: str) -> Method:
    return REGISTRY[name]
