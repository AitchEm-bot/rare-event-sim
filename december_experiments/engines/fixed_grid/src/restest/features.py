"""Instances and features, computed causally and vectorised.

Two instance types (PLAN.md §4.1):
  * landmark: (patient, L) on a weekly grid L = 56, 63, ..., 365 - H, for patients
    still event-free at L; label = event in (L, L + H].
  * check: every creatinine draw after the personal baseline (draw index >= 3), the
    time points at which a monitor would score a patient.

Every feature at time t uses draws (and troughs) with day <= t ONLY. That is the
causality contract the leakage tests perturb against.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .generator import DAY_KEY, Cohort

FEATURES = ["log_t", "age", "female", "last_logcr", "last_ratio", "max_ratio_30",
            "slope_30", "n_draws_30", "days_since_last", "tac_cv_90", "tac_rel_60"]


@dataclass
class Instances:
    pat: np.ndarray          # patient index into the cohort
    t: np.ndarray            # day the score is made
    label: np.ndarray        # landmark label (event in (t, t+H]); -1 for check instances
    weight: np.ndarray       # patient sampling weight
    X: np.ndarray            # [n, len(FEATURES)]
    end: np.ndarray          # index (exclusive) into cohort draws: draws [pat_start, end) are <= t
    draw_idx: np.ndarray | None = None   # check instances: the draw scored

    def __len__(self):
        return len(self.pat)

    def subset(self, mask) -> "Instances":
        return Instances(self.pat[mask], self.t[mask], self.label[mask], self.weight[mask],
                         self.X[mask], self.end[mask],
                         None if self.draw_idx is None else self.draw_idx[mask])


def landmark_grid(cfg: dict, horizon: int) -> np.ndarray:
    a = cfg["analysis"]
    return np.arange(int(a["landmark_start"]), min(365 - int(horizon), int(a.get("landmark_end", 365))) + 1, int(a["landmark_step"]))


def landmark_pairs(cohort: Cohort, grid: np.ndarray):
    """All (patient, L) in the risk set: no event at or before L."""
    pat = np.repeat(np.arange(cohort.n), len(grid))
    t = np.tile(grid, cohort.n)
    e = cohort.event_day[pat]
    at_risk = (e < 0) | (e > t)
    return pat[at_risk], t[at_risk]


def landmark_labels(cohort: Cohort, pat: np.ndarray, t: np.ndarray, horizon: int) -> np.ndarray:
    e = cohort.event_day[pat]
    return ((e >= 0) & (e > t) & (e <= t + horizon)).astype(np.int8)


def _window_max(values, start, end, maxlen):
    out = np.full(len(start), -np.inf)
    n = len(values)
    for k in range(int(maxlen)):
        idx = start + k
        ok = idx < end
        out = np.where(ok, np.maximum(out, values[np.minimum(idx, n - 1)]), out)
    return out


def _window_sums(arrays, start, end):
    """Sums of each array over [start, end) per row, accumulated within the window only.

    Global cumulative sums would make a patient's features depend (at rounding level) on
    other patients' values; summing inside the window keeps every feature bit-identical
    under any change to other draws (the leakage tests require exact equality).
    """
    out = [np.zeros(len(start)) for _ in arrays]
    if len(start) == 0:
        return out
    n = len(arrays[0])
    maxlen = int((end - start).max()) if len(start) else 0
    for k in range(maxlen):
        idx = start + k
        ok = idx < end
        j = np.minimum(idx, max(n - 1, 0))
        for o, a in zip(out, arrays):
            o += np.where(ok, a[j], 0.0) if n else 0.0
    return out


def compute_features(cohort: Cohort, pat: np.ndarray, t: np.ndarray, cfg: dict):
    """Feature matrix for (pat, t) pairs. Returns (X, end_idx)."""
    a = cfg["analysis"]
    w = int(a["feature_window"])
    nb_req = int(a["baseline_draws"])
    pat = np.asarray(pat, np.int64)
    t = np.asarray(t, np.int64)
    n_inst = len(pat)
    X = np.full((n_inst, len(FEATURES)), np.nan)
    if n_inst == 0:
        return X, np.zeros(0, np.int64)

    key = cohort.d_key
    y = cohort.d_logcr
    day = cohort.d_day.astype(float)
    ps = cohort.pat_start[pat]
    end = np.searchsorted(key, pat * DAY_KEY + t, side="right")
    end = np.maximum(end, ps)                     # no draws -> end == start
    navail = end - ps
    has = navail > 0

    nb = np.minimum(navail, nb_req)
    (sb,) = _window_sums([y], ps, ps + nb)
    with np.errstate(invalid="ignore", divide="ignore"):
        base_t = np.where(nb > 0, sb / np.maximum(nb, 1), np.nan)
    last_i = np.maximum(end - 1, 0)
    last = np.where(has, y[last_i], np.nan)

    ws = np.searchsorted(key, pat * DAY_KEY + (t - w), side="left")
    ws = np.clip(ws, ps, end)
    nw = end - ws
    mx = _window_max(y, ws, end, nw.max() if len(nw) else 0)
    max_ratio = np.where(nw > 0, mx - base_t, np.nan)

    xc = day - 200.0
    sx, sy, sxx, sxy = _window_sums([xc, y, xc * xc, xc * y], ws, end)
    den = nw * sxx - sx * sx
    with np.errstate(invalid="ignore", divide="ignore"):
        slope = np.where((nw >= 2) & (den > 1e-9), (nw * sxy - sx * sy) / den * 7.0, np.nan)

    since = np.where(has, t - cohort.d_day[last_i], np.nan)

    # tacrolimus: CV over 90 d (>= 3 troughs) and mean trough/target over 60 d
    tkey = cohort.t_key
    tr = cohort.t_trough
    rel = tr / cohort.t_target
    tend = np.searchsorted(tkey, pat * DAY_KEY + t, side="right")
    tcv0 = np.searchsorted(tkey, pat * DAY_KEY + (t - int(a["tac_cv_window"])), side="left")
    tcv0 = np.minimum(tcv0, tend)
    ncv = tend - tcv0
    s1, s2 = _window_sums([tr, tr * tr], tcv0, tend)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = s1 / ncv
        var = (s2 - s1 * s1 / ncv) / (ncv - 1)
        tac_cv = np.where(ncv >= 3, np.sqrt(np.maximum(var, 0.0)) / mean, np.nan)
    trel0 = np.searchsorted(tkey, pat * DAY_KEY + (t - int(a["tac_rel_window"])), side="left")
    trel0 = np.minimum(trel0, tend)
    nrel = tend - trel0
    (srel,) = _window_sums([rel], trel0, tend)
    with np.errstate(invalid="ignore", divide="ignore"):
        tac_rel = np.where(nrel >= 1, srel / nrel, np.nan)

    X[:, 0] = np.log(t / 100.0)
    X[:, 1] = cohort.age[pat]
    X[:, 2] = cohort.female[pat].astype(float)
    X[:, 3] = last
    X[:, 4] = last - base_t
    X[:, 5] = max_ratio
    X[:, 6] = slope
    X[:, 7] = nw
    X[:, 8] = since
    X[:, 9] = tac_cv
    X[:, 10] = tac_rel
    return X, end


def build_landmarks(cohort: Cohort, cfg: dict, horizon: int) -> Instances:
    grid = landmark_grid(cfg, horizon)
    pat, t = landmark_pairs(cohort, grid)
    X, end = compute_features(cohort, pat, t, cfg)
    return Instances(pat, t, landmark_labels(cohort, pat, t, horizon), cohort.weight[pat], X, end)


def build_all_landmarks(cohort: Cohort, cfg: dict, horizons) -> dict:
    """Landmark instances for several horizons, computing features once on the union grid."""
    horizons = sorted(int(h) for h in horizons)
    grid = landmark_grid(cfg, min(horizons))
    pat, t = landmark_pairs(cohort, grid)
    X, end = compute_features(cohort, pat, t, cfg)
    out = {}
    for h in horizons:
        keep = t <= 365 - h
        out[h] = Instances(pat[keep], t[keep], landmark_labels(cohort, pat[keep], t[keep], h),
                           cohort.weight[pat[keep]], X[keep], end[keep])
    return out


def build_checks(cohort: Cohort, cfg: dict) -> Instances:
    """One instance per post-baseline draw (draw index >= baseline_draws)."""
    nb = int(cfg["analysis"]["baseline_draws"])
    idx = np.flatnonzero(cohort.d_pos >= nb)
    pat = cohort.d_pat[idx]
    t = cohort.d_day[idx]
    X, end = compute_features(cohort, pat, t, cfg)
    return Instances(pat, t, np.full(len(idx), -1, np.int8), cohort.weight[pat], X, end, idx)
