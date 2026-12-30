"""Supervised DETECTORS for the monitoring frame (review run; DECISIONS D14).

In the main analysis the supervised monitors (LR, LightGBM, hybrid) score each draw with the
primary-horizon (H = 30) landmark PREDICTION model. A detector is trained instead on the monitoring
instances themselves (every post-baseline draw, features as of that draw) with a detection label:

    d14   rejection diagnosed within 14 days after the draw (computable in a real study)
    prod  the draw lies inside the simulated rejection prodrome [E - L, E - 1] (not computable in
          practice: an upper bound on what better labels could give supervised training)

each with and without time since transplant (log t) among the inputs (suffix _nc = no calendar).
Learners: LR and LightGBM on the landmark feature set, and the hybrid (LR on CUSUM summaries +
tacrolimus, + log t unless _nc). Tuning is nested inside the training patients, as for every model.
Thresholds are set as for every other monitor: without labels, on out-of-fold scores, to the same
total alarm burden.
"""
from __future__ import annotations

import numpy as np

from . import metrics as M
from . import monitoring as MON
from .data import Bundle
from .methods import CAL_COL, Cusum, hybrid_features
from .models import make_lgbm, make_lr, tune_and_fit

LEARNERS = ("lr", "lgbm", "hyb")
LABELS = ("d14", "prod")
DET_WINDOW = 14
HYB_CAL = 4                    # log_t column of hybrid_features()


def det_labels(b: Bundle, label: str) -> np.ndarray:
    """Detection label of every check instance (post-baseline draw) of a bundle."""
    c, pat, t = b.cohort, b.ck.pat, b.ck.t
    e = c.event_day[pat]
    ev = c.event[pat]
    if label == "d14":
        y = ev & (e - t >= 1) & (e - t <= DET_WINDOW)
    elif label == "prod":
        y = ev & (t >= e - c.prodrome_len[pat]) & (t <= e - 1)
    else:
        raise ValueError(label)
    return y.astype(np.int8)


class Detector:
    probabilistic, monitors, mode = True, True, "run"

    def __init__(self, learner: str, label: str, calendar: bool = True):
        if learner not in LEARNERS or label not in LABELS:
            raise ValueError((learner, label))
        self.learner, self.label, self.calendar = learner, label, calendar
        self.name = f"{learner}_{label}" + ("" if calendar else "_nc")

    def _X(self, b: Bundle, state) -> np.ndarray:
        if self.learner == "hyb":
            a = b.cfg["analysis"]
            X = hybrid_features(b, b.ck, state["sigma"], state["k"], state["h"], state["nb"],
                                int(a["feature_window"]))
            return X if self.calendar else np.delete(X, HYB_CAL, axis=1)
        return b.ck.X if self.calendar else np.delete(b.ck.X, CAL_COL, axis=1)

    def fit(self, dev: Bundle, pat_mask: np.ndarray, rng) -> dict:
        cfg = dev.cfg
        state = {}
        if self.learner == "hyb":
            state.update(Cusum().fit(dev, int(cfg["analysis"]["primary_horizon"]), None, pat_mask, rng))
        rows = np.flatnonzero(pat_mask[dev.ck.pat])
        X = self._X(dev, state)[rows]
        y = det_labels(dev, self.label)[rows]
        if self.learner == "lgbm":
            mc = cfg["models"]["lgbm"]
            seed = int(rng.integers(0, 2**31 - 1))
            factory, grid = (lambda p: make_lgbm(p, mc, seed)), list(mc["grid"])
        else:
            mc = cfg["models"]["lr"]
            factory, grid = (lambda C: make_lr(C, int(mc["max_iter"]))), [float(c) for c in mc["C_grid"]]
        model, best = tune_and_fit(factory, grid, X, y, np.ones(len(rows)), dev.ck.pat[rows], dev.cohort.event,
                                   int(cfg["validation"]["inner_folds"]), rng)
        state.update(model=model, params=best)
        return state

    def check_scores(self, state, b: Bundle) -> np.ndarray:
        out = np.full(len(b.cohort.d_pat), np.nan)
        out[b.ck.draw_idx] = state["model"].predict(self._X(b, state))
        return out


ALL = [Detector(l, y, c) for l in LEARNERS for y in LABELS for c in (True, False)]


def _rec(method, strategy, metric, value, true=np.nan, true_alt=np.nan, H=30):
    return {"horizon": int(H), "method": method, "strategy": strategy, "metric": metric,
            "value": float(value), "true": float(true), "true_alt": float(true_alt),
            "ci_lo": np.nan, "ci_hi": np.nan}


def _alarm(score, thr):
    return np.where(np.isfinite(score), score > thr, False)


def detector_records(det: Detector, dev: Bundle, test: Bundle, cfg: dict, fold_pat: np.ndarray, rng,
                     refractory: str = "refractory30") -> list[dict]:
    """Monitoring records for one detector (same layout as evaluation.monitoring_eval), plus the
    per-draw detection AUROC (internal vs true) and the refractory-episode comparison at the target."""
    from .evaluation import MON_KEYS
    a = cfg["analysis"]
    H = int(a["primary_horizon"])
    target = float(a["fa_target_per_year"])
    n = dev.cohort.n
    st_all = det.fit(dev, np.ones(n, bool), rng)
    s_app = det.check_scores(st_all, dev)
    oof = np.full(len(dev.cohort.d_pat), np.nan)
    for f in range(int(fold_pat.max()) + 1):
        te = fold_pat == f
        st = det.fit(dev, ~te, rng)
        draws = te[dev.cohort.d_pat]
        oof[draws] = det.check_scores(st, dev)[draws]
    s_test = det.check_scores(st_all, test)
    recs = []

    # detection discrimination over check instances (per-draw AUROC for the detector's own label)
    y_dev, y_test = det_labels(dev, det.label), det_labels(test, det.label)
    ck_d, ck_t = dev.ck.draw_idx, test.ck.draw_idx
    au_true = M.auroc(y_test, s_test[ck_t], test.ck.weight)
    recs.append(_rec(det.name, "true", "det_auroc", au_true, H=H))
    recs.append(_rec(det.name, "apparent", "det_auroc", M.auroc(y_dev, s_app[ck_d]), true=au_true, H=H))
    recs.append(_rec(det.name, "cv", "det_auroc", M.auroc(y_dev, oof[ck_d]), true=au_true, H=H))
    recs.append(_rec(det.name, "apparent", "det_n_pos", float(y_dev.sum()), H=H))

    def ev(b, alarm, kind, mode="run"):
        return MON.evaluate(b.cohort, alarm, MON.episode_starts(b.cohort, alarm, mode), kind, cfg)

    thr_app = MON.calibrate_threshold(dev.cohort, s_app, target, cfg)
    thr_cv = MON.calibrate_threshold(dev.cohort, oof, target, cfg)
    al_test = _alarm(s_test, thr_cv)
    t_true, t_study = ev(test, al_test, "true"), ev(test, al_test, "study")
    for key in MON_KEYS:
        recs.append(_rec(det.name, "mon_true", key, t_true[key], true_alt=t_study[key], H=H))
    for strat, al in (("mon_apparent", _alarm(s_app, thr_app)), ("mon_cv", _alarm(oof, thr_cv))):
        e = ev(dev, al, "study")
        for key in MON_KEYS:
            recs.append(_rec(det.name, strat, key, e[key], true=t_true[key], true_alt=t_study[key], H=H))
        recs.append(_rec(det.name, strat, "n_detected", e["n_detected"], H=H))
    for tgt in a["fa_targets_amoc"]:
        al = _alarm(s_test, MON.calibrate_threshold(dev.cohort, oof, float(tgt), cfg))
        e, es = ev(test, al, "true"), ev(test, al, "study")
        for key in MON_KEYS:
            recs.append(_rec(det.name, f"amoc@{float(tgt):g}", key, e[key], true_alt=es[key], H=H))
    thr_r = MON.calibrate_threshold(dev.cohort, oof, target, cfg, mode=refractory)
    al = _alarm(s_test, thr_r)
    e, es = ev(test, al, "true", refractory), ev(test, al, "study", refractory)
    for key in MON_KEYS:
        recs.append(_rec(det.name, f"refr30@{target:g}", key, e[key], true_alt=es[key], H=H))
    test.extra.pop("cusum_cache", None)
    dev.extra.pop("cusum_cache", None)
    return recs
