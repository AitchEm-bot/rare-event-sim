"""Per-patient trajectory monitoring: CUSUM on deviations from the patient's own baseline,
and the fixed reference-change-value (RCV) rule.

CUSUM (PLAN.md §4.2, M3):
    mu_i    = mean log-creatinine of the patient's first n_b draws (own baseline)
    sigma   = pooled robust within-patient SD, estimated from TRAINING patients only
              (successive differences, label-free)
    z_ij    = (y_ij - mu_i) / (sigma * sqrt(1 + 1/n_b))       for draws j >= n_b
    S_ij    = max(0, S_i,j-1 + z_ij - k)                      updated ONLY at draws
Alarm when S > h. After an alarm S resets to 0 (monitoring). The landmark score is
the non-reset S at the latest draw <= t. h is calibrated label-free so the TOTAL alarm
rate on training patients equals a target (alarms per patient-year).

The old project's CUSUM accumulated a daily LOCF series, so every lab was counted
once per day until the next draw (LEARNINGS.md §4). Here every draw counts once.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .generator import Cohort


def baseline_mean(cohort: Cohort, n_b: int = 3) -> np.ndarray:
    """Per-patient mean log-creatinine of the first n_b draws (NaN if no draws)."""
    cnt = cohort.pat_stop - cohort.pat_start
    nb = np.minimum(cnt, n_b)
    cy = np.concatenate([[0.0], np.cumsum(cohort.d_logcr)])
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(nb > 0, (cy[cohort.pat_start + nb] - cy[cohort.pat_start]) / np.maximum(nb, 1), np.nan)


def sigma_hat(cohort: Cohort, pat_mask: np.ndarray | None = None) -> float:
    """Robust pooled within-patient SD of log-creatinine (successive differences)."""
    same = cohort.d_pat[1:] == cohort.d_pat[:-1]
    if pat_mask is not None:
        same &= pat_mask[cohort.d_pat[1:]]
    d = np.diff(cohort.d_logcr)[same]
    if len(d) < 5:
        raise ValueError("too few within-patient pairs to estimate sigma")
    return float(1.4826 * np.median(np.abs(d)) / np.sqrt(2.0))


def _padded(cohort: Cohort):
    n = cohort.n
    m = int(cohort.d_pos.max()) + 1 if len(cohort.d_pos) else 1
    Y = np.full((n, m), np.nan)
    Y[cohort.d_pat, cohort.d_pos] = cohort.d_logcr
    return Y


@dataclass
class CusumPaths:
    z: np.ndarray            # per draw (NaN for baseline draws)
    s: np.ndarray            # per draw, non-reset statistic (0 for baseline draws)
    alarm: np.ndarray        # per draw, reset-CUSUM alarm (all False if h is None)
    alarms_cum: np.ndarray   # per draw, cumulative alarms so far (inclusive)


def z_matrix(cohort: Cohort, sigma: float, n_b: int = 3) -> np.ndarray:
    """Standardised residuals [patients, draw position]; NaN for baseline draws/padding."""
    Y = _padded(cohort)
    nfirst = np.sum(~np.isnan(Y[:, :n_b]), axis=1)
    mu = np.nansum(Y[:, :n_b], axis=1) / np.maximum(nfirst, 1)
    Z = (Y - mu[:, None]) / (sigma * np.sqrt(1.0 + 1.0 / n_b))
    Z[:, :n_b] = np.nan
    return Z


def _recursions(Z: np.ndarray, k: float, h: float | None, n_b: int):
    n, m = Z.shape
    S_mat = np.zeros((n, m))
    A_mat = np.zeros((n, m), dtype=bool)
    s = np.zeros(n)
    s2 = np.zeros(n)
    for j in range(n_b, m):
        zj = Z[:, j]
        ok = ~np.isnan(zj)
        zz = np.where(ok, zj, 0.0)
        s = np.where(ok, np.maximum(0.0, s + zz - k), s)
        S_mat[:, j] = s
        if h is not None:
            s2 = np.where(ok, np.maximum(0.0, s2 + zz - k), s2)
            al = ok & (s2 > h)
            A_mat[:, j] = al
            s2 = np.where(al, 0.0, s2)
    return S_mat, A_mat


def _alarm_count(Z: np.ndarray, k: float, h: float, n_b: int) -> int:
    n, m = Z.shape
    s2 = np.zeros(n)
    count = 0
    for j in range(n_b, m):
        zj = Z[:, j]
        ok = ~np.isnan(zj)
        s2 = np.where(ok, np.maximum(0.0, s2 + np.where(ok, zj, 0.0) - k), s2)
        al = ok & (s2 > h)
        count += int(al.sum())
        s2 = np.where(al, 0.0, s2)
    return count


def run(cohort: Cohort, sigma: float, k: float, h: float | None = None, n_b: int = 3) -> CusumPaths:
    Z = z_matrix(cohort, sigma, n_b)
    S_mat, A_mat = _recursions(Z, k, h, n_b)
    p, q = cohort.d_pat, cohort.d_pos
    return CusumPaths(z=Z[p, q], s=S_mat[p, q], alarm=A_mat[p, q],
                      alarms_cum=np.cumsum(A_mat, axis=1)[p, q])


def monitoring_start(cohort: Cohort, n_b: int = 3) -> np.ndarray:
    """Day monitoring starts per patient (day of the n_b-th draw); -1 if never."""
    start = np.full(cohort.n, -1, np.int64)
    ok = (cohort.pat_stop - cohort.pat_start) > n_b - 1
    idx = cohort.pat_start[ok] + (n_b - 1)
    start[ok] = cohort.d_day[idx]
    return start


def exposure_years(cohort: Cohort, n_b: int = 3) -> np.ndarray:
    """Monitored time per patient: from monitoring start to end_day (years)."""
    st = monitoring_start(cohort, n_b)
    yrs = np.where(st >= 0, (cohort.end_day - st) / 365.25, 0.0)
    return np.maximum(yrs, 0.0)


def calibrate_h(cohort: Cohort, sigma: float, k: float, target: float,
                pat_mask: np.ndarray | None = None, n_b: int = 3,
                lo: float = 0.0, hi: float = 60.0, iters: int = 40) -> float:
    """Smallest h (bisection) whose total alarm rate on masked patients is <= target/yr."""
    mask = np.ones(cohort.n, bool) if pat_mask is None else pat_mask
    expo = float(exposure_years(cohort, n_b)[mask].sum())
    if expo <= 0:
        return hi
    Z = z_matrix(cohort, sigma, n_b)[mask]

    def rate(h):
        return _alarm_count(Z, k, h, n_b) / expo

    if rate(hi) > target:
        return hi
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) <= target:
            hi = mid
        else:
            lo = mid
    return hi


class CusumCache:
    """Non-reset S does not depend on h; cache it per sigma to avoid recomputation."""

    def __init__(self, cohort: Cohort, k: float, n_b: int = 3):
        self.cohort, self.k, self.n_b = cohort, k, n_b
        self._s = {}

    def paths(self, sigma: float, h: float | None = None) -> CusumPaths:
        key = (round(sigma, 12), None if h is None else round(h, 12))
        if key not in self._s:
            self._s[key] = run(self.cohort, sigma, self.k, h, self.n_b)
        return self._s[key]


# --------------------------------------------------------------------------- RCV rule
def rcv_scores(cohort: Cohort, n_b: int = 3) -> np.ndarray:
    """Per-draw score min(r_j, r_{j-1}), r = log-ratio to own baseline; NaN before monitoring."""
    Y = _padded(cohort)
    nfirst = np.sum(~np.isnan(Y[:, :n_b]), axis=1)
    mu = np.nansum(Y[:, :n_b], axis=1) / np.maximum(nfirst, 1)
    R = Y - mu[:, None]
    prev = np.full_like(R, np.nan)
    prev[:, 1:] = R[:, :-1]
    S = np.fmin(R, prev)          # fmin ignores NaN only if one side is NaN -> handle below
    S = np.where(np.isnan(R) | np.isnan(prev), np.nan, S)
    S[:, :n_b] = np.nan
    return S[cohort.d_pat, cohort.d_pos]


def score_at(per_draw_score: np.ndarray, cohort: Cohort, end: np.ndarray, pat: np.ndarray,
             fill: float = 0.0) -> np.ndarray:
    """Value of a per-draw score at the latest draw <= t (end index exclusive)."""
    has = end > cohort.pat_start[pat]
    idx = np.maximum(end - 1, 0)
    v = per_draw_score[idx] if len(per_draw_score) else np.zeros(len(end))
    v = np.where(has, v, fill)
    return np.where(np.isnan(v), fill, v)


def window_max_score(per_draw_score: np.ndarray, cohort: Cohort, end: np.ndarray,
                     pat: np.ndarray, t: np.ndarray, window: int, fill: float = 0.0) -> np.ndarray:
    """Max of a per-draw score over draws in [t - window, t]."""
    from .generator import DAY_KEY
    ps = cohort.pat_start[pat]
    ws = np.searchsorted(cohort.d_key, pat.astype(np.int64) * DAY_KEY + (t - window), side="left")
    ws = np.clip(ws, ps, end)
    nw = end - ws
    out = np.full(len(end), -np.inf)
    vals = np.where(np.isnan(per_draw_score), -np.inf, per_draw_score)
    nmax = int(nw.max()) if len(nw) else 0
    for kk in range(nmax):
        i = ws + kk
        ok = i < end
        out = np.where(ok, np.maximum(out, vals[np.minimum(i, len(vals) - 1)]), out)
    return np.where(np.isfinite(out), out, fill)
