"""Monitoring-frame evaluation (PLAN.md §4.1): alarm episodes, detection windows,
false alarms per patient-year and lead time.

Windows (DECISIONS D5):
  study : [E - 30, E - 1]                 what a real study can compute
  true  : [E - L_i - grace, E - 1]        locked to the simulated prodrome (evaluation only)
An event is DETECTED if any alarm draw falls in its window; lead = E - first such day.
A FALSE alarm is an episode starting outside every window. Exposure for false alarms
excludes window time. The total alarm burden counts every episode over all monitored time;
thresholds are calibrated to it, label-free (DECISIONS D7).
"""
from __future__ import annotations

import numpy as np

from .cusum import exposure_years, monitoring_start
from .generator import Cohort


def episode_starts(cohort: Cohort, alarm: np.ndarray, mode: str) -> np.ndarray:
    """Episode-start flags per draw.

    'each'         every alarm draw is an episode (reset CUSUM)
    'run'          first draw of each run of consecutive alarmed draws
    'refractoryR'  an alarm starts an episode unless the same patient's previous alarm was at most
                   R days earlier (alarms separated by <= R days form one episode), e.g. 'refractory30'
    """
    alarm = np.asarray(alarm, bool)
    if mode == "each":
        return alarm.copy()
    if mode.startswith("refractory"):
        r = int(mode[len("refractory"):])
        idx = np.flatnonzero(alarm)
        start = np.ones(len(idx), bool)
        if len(idx) > 1:
            same = cohort.d_pat[idx[1:]] == cohort.d_pat[idx[:-1]]
            close = (cohort.d_day[idx[1:]] - cohort.d_day[idx[:-1]]) <= r
            start[1:] = ~(same & close)
        out = np.zeros_like(alarm)
        out[idx[start]] = True
        return out
    if mode != "run":
        raise ValueError(mode)
    prev = np.zeros_like(alarm)
    prev[1:] = alarm[:-1] & (cohort.d_pat[1:] == cohort.d_pat[:-1])
    return alarm & ~prev


def window_bounds(cohort: Cohort, kind: str, cfg: dict):
    a = cfg["analysis"]
    e = cohort.event_day
    we = np.where(cohort.event, e - 1, -1)
    if kind == "study":
        ws = np.where(cohort.event, e - int(a["study_window_days"]), -1)
    elif kind == "true":
        ws = np.where(cohort.event,
                      np.floor(e - cohort.prodrome_len - int(a["true_window_grace_days"])).astype(np.int64),
                      -1)
    else:
        raise ValueError(kind)
    return ws.astype(np.int64), we.astype(np.int64)


def _wmedian(x, w):
    if len(x) == 0:
        return float("nan")
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    return float(x[o][np.searchsorted(cw, 0.5 * cw[-1])])


def evaluate(cohort: Cohort, alarm: np.ndarray, starts: np.ndarray, kind: str, cfg: dict,
             pat_mask: np.ndarray | None = None) -> dict:
    """Sensitivity, false alarms / patient-year, lead time, and total alarm burden."""
    nb = int(cfg["analysis"]["baseline_draws"])
    mask = np.ones(cohort.n, bool) if pat_mask is None else np.asarray(pat_mask, bool)
    w = cohort.weight
    ws, we = window_bounds(cohort, kind, cfg)
    mstart = monitoring_start(cohort, nb)
    expo = exposure_years(cohort, nb)

    # window overlap with monitored time (events only)
    lo = np.maximum(ws, np.maximum(mstart, 0))
    overlap = np.where(cohort.event & (mstart >= 0), np.maximum(we - lo, 0) / 365.25, 0.0)
    fa_expo = np.maximum(expo - overlap, 0.0)

    dp, dd = cohort.d_pat, cohort.d_day
    in_win = cohort.event[dp] & (dd >= ws[dp]) & (dd <= we[dp])
    m_d = mask[dp]

    det_draw = alarm & in_win & m_d
    first = np.full(cohort.n, np.iinfo(np.int64).max)
    np.minimum.at(first, dp[det_draw], dd[det_draw])
    detected = first < np.iinfo(np.int64).max
    ev = cohort.event & mask
    n_ev_w = float(w[ev].sum())
    sens = float(w[ev & detected].sum() / n_ev_w) if n_ev_w > 0 else float("nan")
    lead_pat = ev & detected
    leads = (cohort.event_day - first)[lead_pat].astype(float)
    lead_med = _wmedian(leads, w[lead_pat])
    # mean warning time over ALL events (undetected events count 0 days)
    lead0 = float((w[lead_pat] * leads).sum() / n_ev_w) if n_ev_w > 0 else float("nan")

    false_start = starts & ~in_win & m_d
    n_false = np.bincount(dp[false_start], minlength=cohort.n).astype(float)
    n_all = np.bincount(dp[starts & m_d], minlength=cohort.n).astype(float)
    fa_den = float((w * fa_expo)[mask].sum())
    burden_den = float((w * expo)[mask].sum())
    return {
        "sens": sens,
        "fa_py": float((w * n_false)[mask].sum() / fa_den) if fa_den > 0 else float("nan"),
        "lead": lead_med,
        "burden_py": float((w * n_all)[mask].sum() / burden_den) if burden_den > 0 else float("nan"),
        "lead0_mean": lead0,
        "alarm_draws_py": (float((w[dp] * (alarm & m_d)).sum() / burden_den) if burden_den > 0
                           else float("nan")),
        "n_events": float(ev.sum()),
        "n_detected": float((ev & detected).sum()),
    }


def burden_rate(cohort: Cohort, alarm: np.ndarray, mode: str, cfg: dict,
                pat_mask: np.ndarray | None = None) -> float:
    nb = int(cfg["analysis"]["baseline_draws"])
    mask = np.ones(cohort.n, bool) if pat_mask is None else pat_mask
    starts = episode_starts(cohort, alarm, mode)
    expo = float((cohort.weight * exposure_years(cohort, nb))[mask].sum())
    n = float((cohort.weight[cohort.d_pat] * (starts & mask[cohort.d_pat])).sum())
    return n / expo if expo > 0 else float("nan")


def calibrate_threshold(cohort: Cohort, score: np.ndarray, target: float, cfg: dict,
                        pat_mask: np.ndarray | None = None, iters: int = 50, mode: str = "run") -> float:
    """Smallest threshold whose alarm burden (episodes of the given mode) on masked patients is <= target."""
    valid = np.isfinite(score)
    if pat_mask is not None:
        valid &= pat_mask[cohort.d_pat]
    if not valid.any():
        return float("inf")
    lo = float(np.min(score[valid])) - 1e-9
    hi = float(np.max(score[valid])) + 1e-9

    def rate(th):
        al = np.where(np.isfinite(score), score > th, False)
        return burden_rate(cohort, al, mode, cfg, pat_mask)

    if rate(hi) > target:
        return hi
    if rate(lo) <= target:
        return lo
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) <= target:
            hi = mid
        else:
            lo = mid
    return hi
