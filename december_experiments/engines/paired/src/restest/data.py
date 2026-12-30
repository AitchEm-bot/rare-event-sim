"""Bundles (cohort + precomputed instances), the shared large test cohort, the oracle
ceiling, and fidelity diagnostics (PLAN.md §2.4, §7).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import joblib
import numpy as np

from . import cusum as cs
from . import generator as gen
from .features import Instances, build_all_landmarks, build_checks
from .metrics import auprc, auroc

TEST_SPAWN_KEY = 10**6          # test cohorts come from a branch no development cohort uses
TEST_PID_OFFSET = 10**8         # disjoint patient-id namespace


@dataclass
class Bundle:
    cohort: gen.Cohort
    lm: dict                     # horizon -> Instances
    ck: Instances
    cfg: dict
    extra: dict = field(default_factory=dict)


def make_bundle(cohort: gen.Cohort, cfg: dict, horizons=None) -> Bundle:
    horizons = cfg["analysis"]["horizons"] if horizons is None else horizons
    return Bundle(cohort, build_all_landmarks(cohort, cfg, horizons), build_checks(cohort, cfg), cfg)


def replicate_seedseq(cfg: dict, rep: int) -> np.random.SeedSequence:
    """Development cohorts share seeds across scenarios (common random numbers)."""
    return np.random.SeedSequence(int(cfg["seed"]), spawn_key=(int(rep),))


def dev_cohort(cfg: dict, rep: int) -> gen.Cohort:
    ss = replicate_seedseq(cfg, rep).spawn(1)[0]
    c = cfg["cohort"]
    return gen.generate_cohort(cfg, ss, int(c["n_patients"]), n_events=int(c["n_events"]))


def test_cohort(cfg: dict) -> gen.Cohort:
    c, tc = cfg["cohort"], cfg["test_cohort"]
    ss = np.random.SeedSequence(int(cfg["seed"]), spawn_key=(TEST_SPAWN_KEY,))
    return gen.generate_cohort(cfg, ss, int(tc["n_patients"]),
                               prevalence=int(c["n_events"]) / int(c["n_patients"]),
                               max_events_kept=int(tc["max_events_kept"]),
                               max_nonevents_kept=int(tc["max_nonevents_kept"]),
                               pid_offset=TEST_PID_OFFSET)


# --------------------------------------------------------------------------- oracle
def event_time_cdf(day, cfg: dict) -> np.ndarray:
    lo, hi = (float(v) for v in cfg["events"]["window"])
    sc = float(cfg["events"]["timing_scale_days"])
    d = np.clip(np.asarray(day, float), lo, hi)
    return (1.0 - np.exp(-(d - lo) / sc)) / (1.0 - np.exp(-(hi - lo) / sc))


def oracle_scores(b: Bundle, horizon: int) -> np.ndarray:
    """Full-information ceiling (a reference, not a method). A perfect reader who sees the
    TRUE noise-free prodrome at the latest draw <= t ranks every visible prodrome first;
    otherwise ranks by the true risk of an event in (t, t+H]: relative risk x probability
    mass of the event-time distribution in the window."""
    inst = b.lm[horizon]
    cfg = b.cfg
    g_at = cs.score_at(b.cohort.d_g, b.cohort, inst.end, inst.pat, fill=0.0)
    p_i = 1.0 - (1.0 - float(b.cohort.meta["p0"])) ** b.cohort.rr[inst.pat]
    f_t = event_time_cdf(inst.t, cfg)
    mass = event_time_cdf(inst.t + horizon, cfg) - f_t
    prior = p_i * mass / np.maximum(1.0 - p_i * f_t, 1e-12)   # P(event in window | at risk at t)
    return np.where(g_at > 0, 10.0 + g_at, prior)


def oracle_summary(b: Bundle) -> dict:
    out = {}
    for h, inst in b.lm.items():
        s = oracle_scores(b, h)
        out[f"oracle_auroc_h{h}"] = auroc(inst.label, s, inst.weight)
        out[f"oracle_auprc_h{h}"] = auprc(inst.label, s, inst.weight)
        out[f"prevalence_h{h}"] = float((inst.weight * inst.label).sum() / inst.weight.sum())
    return out


# --------------------------------------------------------------------------- fidelity
def fidelity(b: Bundle) -> dict:
    """Plausibility diagnostics of a (test) cohort against PARAMETERS.md targets."""
    c, cfg = b.cohort, b.cfg
    w = c.weight
    nb = int(cfg["analysis"]["baseline_draws"])
    out = {}
    # F1 within-patient variability: pure measurement residual and the robust estimator
    resid = c.d_logcr - c.d_mu
    out["F1_resid_sd"] = float(np.std(resid))
    out["F1_sigma_hat_robust"] = cs.sigma_hat(c)
    # F2 draws per patient (non-events: full follow-up)
    cnt = np.bincount(c.d_pat, minlength=c.n)
    ne = ~c.event
    out["F2_draws_per_nonevent_patient"] = float(np.average(cnt[ne], weights=w[ne])) if ne.any() else float("nan")
    # F3 baseline eGFR (true stable creatinine)
    egfr0 = gen.ckd_epi_2021(np.exp(c.log_base), c.age, c.female)
    q = np.quantile(egfr0, [0.25, 0.5, 0.75])
    out["F3_baseline_egfr_q25"], out["F3_baseline_egfr_median"], out["F3_baseline_egfr_q75"] = map(float, q)
    out["F3_baseline_creatinine_median"] = float(np.exp(np.median(c.log_base)))
    # F4 tacrolimus IPV bins (true) and observed trough CV (>= 3 troughs)
    edges = cfg["tacrolimus"]["ipv_edges"]
    hist = np.histogram(c.ipv, bins=edges, weights=w)[0]
    out["F4_ipv_bin_shares"] = (hist / hist.sum()).round(4).tolist()
    tcount = np.bincount(c.t_pat, minlength=c.n)
    s1 = np.bincount(c.t_pat, weights=c.t_trough, minlength=c.n)
    s2 = np.bincount(c.t_pat, weights=c.t_trough ** 2, minlength=c.n)
    ok = tcount >= 3
    with np.errstate(invalid="ignore", divide="ignore"):
        var = (s2 - s1 ** 2 / tcount) / (tcount - 1)
        cv = np.sqrt(np.maximum(var, 0)) / (s1 / tcount)
    out["F4_observed_trough_cv_median"] = float(np.median(cv[ok])) if ok.any() else float("nan")
    for lo, hi, _ in cfg["tacrolimus"]["targets"]:
        sel = (c.t_day >= lo) & (c.t_day <= hi)
        out[f"F4_trough_median_d{lo}_{hi}"] = float(np.median(c.t_trough[sel])) if sel.any() else float("nan")
    # F5/F6 incidence and timing
    out["F5_prevalence_weighted"] = float((w * c.event).sum() / w.sum())
    if c.event.any():
        qd = np.quantile(c.event_day[c.event], [0.25, 0.5, 0.75])
        out["F6_event_day_q25"], out["F6_event_day_median"], out["F6_event_day_q75"] = map(float, qd)
        out["F6_share_events_by_day180"] = float(np.mean(c.event_day[c.event] <= 180))
        # F7 observed rise at the last draw before the event (vs own baseline)
        ev_idx = np.flatnonzero(c.event)
        stop, start = c.pat_stop[ev_idx], c.pat_start[ev_idx]
        has = stop - start > nb
        base = cs.baseline_mean(c, nb)[ev_idx]
        last = c.d_logcr[np.maximum(stop - 1, 0)]
        ratio = np.exp(last - base)[has]
        out["F7_observed_ratio_last_predx_median"] = float(np.median(ratio)) if len(ratio) else float("nan")
        out["F7_true_rise_median"] = float(np.median(c.rise[c.event]))
        out["F7_share_ratio_ge_1.2"] = float(np.mean(ratio >= 1.2)) if len(ratio) else float("nan")
    # F8 non-event patients with a transient rise >= 20% above own baseline after baseline
    rcv = cs.rcv_scores(c, nb)          # min of consecutive log-ratios
    r1 = c.d_logcr - cs.baseline_mean(c, nb)[c.d_pat]
    post = c.d_pos >= nb
    any20 = np.zeros(c.n, bool)
    np.logical_or.at(any20, c.d_pat[post], r1[post] >= np.log(1.2))
    out["F8_nonevent_any_draw_ge_1.2x_baseline"] = float(np.average(any20[ne], weights=w[ne])) if ne.any() else float("nan")
    any15x2 = np.zeros(c.n, bool)
    np.logical_or.at(any15x2, c.d_pat, np.nan_to_num(rcv, nan=-1) > np.log(cfg["analysis"]["rcv_ratio"]))
    out["F8_nonevent_rcv_rule_alarm_share"] = float(np.average(any15x2[ne], weights=w[ne])) if ne.any() else float("nan")
    # F9 eGFR is exactly CKD-EPI 2021 of the observed creatinine
    re = gen.ckd_epi_2021(c.d_cr, c.age[c.d_pat], c.female[c.d_pat])
    out["F9_egfr_recompute_max_abs_diff"] = float(np.max(np.abs(re - c.d_egfr))) if len(re) else 0.0
    return out


# --------------------------------------------------------------------------- cache
def test_bundle(cfg: dict, cache_dir: Path | None = None) -> Bundle:
    """Build (or load) the scenario's test bundle, with oracle and fidelity summaries."""
    name = cfg["scenario"]["name"]
    path = Path(cache_dir) / f"{name}_test.joblib" if cache_dir is not None else None
    if path is not None and path.exists():
        return joblib.load(path)
    b = make_bundle(test_cohort(cfg), cfg)
    b.extra["oracle"] = oracle_summary(b)
    b.extra["fidelity"] = fidelity(b)
    b.extra["meta"] = b.cohort.meta
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        joblib.dump(b, tmp, compress=0)
        tmp.replace(path)
    return b
