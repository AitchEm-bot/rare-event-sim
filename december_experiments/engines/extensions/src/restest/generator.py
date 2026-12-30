"""Synthetic post-transplant creatinine monitoring cohorts (PLAN.md §2, PARAMETERS.md §2).

Per patient i, at a creatinine draw on day t (draws start at day 30):

    y_it = log B_i + drift_i * (t - 30) / 365 + g_i(t) + c_i(t) + eps_it,  eps ~ N(0, sigma_w^2)

    g_i : rejection prodrome, a linear ramp in log-creatinine over [E_i - L_i, E_i]
          reaching log(1 + rise_i) on the diagnosis day E_i (event patients only)
    c_i : non-rejection excursions (half-sine bumps, Poisson in time, all patients)

Observed creatinine = round(exp(y), 2) mg/dL; eGFR is CKD-EPI 2021 of the OBSERVED value.
Tacrolimus troughs carry a patient-level intra-patient variability (IPV) that raises the
event probability (relative risk for IPV >= 30%); they do not form a prodrome.

Development cohorts contain exactly K events (conditional Bernoulli sampling); test cohorts
draw events unconditionally from the same per-patient probabilities. A patient's monitoring
ends the day before their first event.

Review arms (DECISIONS D14; every default leaves cohorts bit-identical to the main analysis):
    r_i(t)   early recovery: + log(1 + a_i) exp(-(t - 30) / tau), a_i log-normal (recovery_median > 0)
    eps      sqrt(1 - f) * white + sqrt(f) * Ornstein-Uhlenbeck (ar_fraction f, corr exp(-lag / tau));
             white is N(0, 1) or a Student-t scaled to SD 1 (t_df > 2); total SD stays sigma_w
    triggered diagnosis: the rejection starts at E - L and its creatinine keeps rising at the same
             log-linear slope until it is diagnosed, at the earliest of (a) a for-cause biopsy 2-7 days
             after the first post-baseline draw in the rejection at >= trigger_ratio x own baseline
             (mean of the first 3 draws), (b) a protocol biopsy (day 90, for a share of patients) once
             the rejection has begun, (c) symptomatic presentation when the rejection has lasted
             presentation_factor x L (capped at day 365). Monitoring ends the day before diagnosis.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

DAY_KEY = 1000          # day < 1000, so key = patient_index * DAY_KEY + day sorts (patient, day)
MONITOR_START = 30      # first possible draw day
FOLLOW_UP_END = 365


@dataclass
class Cohort:
    """One synthetic cohort. Patient arrays have length n; draw arrays are sorted by (patient, day)."""

    pid: np.ndarray
    age: np.ndarray
    female: np.ndarray
    log_base: np.ndarray
    drift: np.ndarray
    ipv: np.ndarray
    rr: np.ndarray
    event: np.ndarray
    event_day: np.ndarray
    prodrome_len: np.ndarray
    rise: np.ndarray
    weight: np.ndarray
    end_day: np.ndarray
    d_pat: np.ndarray
    d_day: np.ndarray
    d_cr: np.ndarray
    d_logcr: np.ndarray
    d_mu: np.ndarray
    d_g: np.ndarray
    d_retest: np.ndarray
    d_egfr: np.ndarray
    t_pat: np.ndarray
    t_day: np.ndarray
    t_trough: np.ndarray
    t_target: np.ndarray
    x_pat: np.ndarray
    x_onset: np.ndarray
    x_dur: np.ndarray
    x_mag: np.ndarray
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        n = len(self.pid)
        idx = np.arange(n)
        self.d_key = self.d_pat.astype(np.int64) * DAY_KEY + self.d_day
        self.pat_start = np.searchsorted(self.d_pat, idx, side="left")
        self.pat_stop = np.searchsorted(self.d_pat, idx, side="right")
        self.d_pos = np.arange(len(self.d_pat)) - self.pat_start[self.d_pat]
        self.t_key = self.t_pat.astype(np.int64) * DAY_KEY + self.t_day
        if len(self.d_key) > 1 and np.any(np.diff(self.d_key) <= 0):
            raise AssertionError("draws are not strictly sorted by (patient, day)")

    @property
    def n(self) -> int:
        return len(self.pid)

    @property
    def n_events(self) -> int:
        return int(self.event.sum())


# --------------------------------------------------------------------------- helpers
def ckd_epi_2021(scr, age, female):
    """CKD-EPI 2021 race-free creatinine equation (Inker et al., NEJM 2021)."""
    scr = np.asarray(scr, float)
    female = np.asarray(female, bool)
    kappa = np.where(female, 0.7, 0.9)
    alpha = np.where(female, -0.241, -0.302)
    sexf = np.where(female, 1.012, 1.0)
    ratio = scr / kappa
    return (142.0 * np.minimum(ratio, 1.0) ** alpha * np.maximum(ratio, 1.0) ** -1.200
            * 0.9938 ** np.asarray(age, float) * sexf)


def high_ipv_fraction(tac_cfg: dict) -> float:
    """Population share of patients with IPV >= the high-IPV threshold (from the bins)."""
    edges = np.asarray(tac_cfg["ipv_edges"], float)
    probs = np.asarray(tac_cfg["ipv_probs"], float)
    thr = float(tac_cfg["high_ipv_threshold"])
    lo, hi = edges[:-1], edges[1:]
    share = np.clip((hi - np.maximum(lo, thr)) / (hi - lo), 0.0, 1.0)
    return float(np.sum(probs * share))


def solve_p0(prevalence: float, frac_high: float, rr: float) -> float:
    """Baseline probability p0 with (1-f) p0 + f (1 - (1-p0)^rr) = prevalence."""
    if not 0.0 < prevalence < 1.0:
        raise ValueError(f"prevalence must be in (0, 1), got {prevalence}")
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        val = (1.0 - frac_high) * mid + frac_high * (1.0 - (1.0 - mid) ** rr)
        if val < prevalence:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def sample_ipv(rng, n: int, edges, probs) -> np.ndarray:
    edges = np.asarray(edges, float)
    probs = np.asarray(probs, float)
    probs = probs / probs.sum()
    b = rng.choice(len(probs), size=n, p=probs)
    return edges[b] + rng.random(n) * (edges[b + 1] - edges[b])


def exact_k(rng, p: np.ndarray, k: int, max_tries: int = 2_000_000) -> np.ndarray:
    """Exact conditional Bernoulli sample: independent Bernoulli(p_i) given sum == k."""
    n = len(p)
    if not 0 <= k <= n:
        raise ValueError(f"cannot place {k} events among {n} patients")
    for _ in range(max_tries):
        ind = rng.random(n) < p
        if int(ind.sum()) == k:
            return ind
    raise RuntimeError(f"exact-K sampling failed for k={k}, n={n}")


def truncated_normal(rng, mean, sd, lo, hi, n) -> np.ndarray:
    out = rng.normal(mean, sd, n)
    bad = (out < lo) | (out > hi)
    while bad.any():
        out[bad] = rng.normal(mean, sd, int(bad.sum()))
        bad = (out < lo) | (out > hi)
    return out


def base_schedule(segments) -> np.ndarray:
    parts = [np.round(np.arange(float(s), float(e) + 1e-9, float(step))) for s, e, step in segments]
    return np.unique(np.concatenate(parts).astype(int))


def schedule_days(rng, n: int, base: np.ndarray, jitter: int, min_spacing: int,
                  lo: int = MONITOR_START, hi: int = FOLLOW_UP_END):
    """Jittered per-patient draw days [n, len(base)] (sorted per row) + spacing-keep mask."""
    days = base[None, :] + rng.integers(-jitter, jitter + 1, size=(n, len(base)))
    days = np.clip(days, lo, hi)
    days.sort(axis=1)
    keep = np.ones(days.shape, dtype=bool)
    last = days[:, 0].copy()
    for j in range(1, days.shape[1]):
        ok = (days[:, j] - last) >= min_spacing
        keep[:, j] = ok
        last = np.where(ok, days[:, j], last)
    return days, keep


def excursion_offset(q_key, q_day, x_pat, x_onset, x_dur, x_mag) -> np.ndarray:
    """Sum of half-sine excursions at query draws. q_key must be sorted ascending."""
    out = np.zeros(len(q_key))
    if len(x_pat) == 0 or len(q_key) == 0:
        return out
    lo = np.searchsorted(q_key, x_pat.astype(np.int64) * DAY_KEY + x_onset, side="left")
    hi = np.searchsorted(q_key, x_pat.astype(np.int64) * DAY_KEY + x_onset + x_dur, side="right")
    lengths = hi - lo
    total = int(lengths.sum())
    if total == 0:
        return out
    which = np.repeat(np.arange(len(x_pat)), lengths)
    offs = np.arange(total) - np.repeat(np.cumsum(lengths) - lengths, lengths)
    idx = np.repeat(lo, lengths) + offs
    u = (q_day[idx] - x_onset[which]) / x_dur[which]
    np.add.at(out, idx, np.log1p(x_mag[which]) * np.sin(np.pi * u))
    return out


def prodrome_offset(q_pat, q_day, event_day, prodrome_len, rise) -> np.ndarray:
    e = event_day[q_pat]
    length = np.maximum(prodrome_len[q_pat], 1e-9)
    r = rise[q_pat]
    frac = np.clip((q_day - (e - length)) / length, 0.0, 1.0)
    on = (e >= 0) & (r > 0) & (q_day <= e)
    return np.where(on, np.log1p(r) * frac, 0.0)


def tacrolimus_target(day, targets) -> np.ndarray:
    day = np.asarray(day)
    out = np.full(day.shape, np.nan)
    for lo, hi, val in targets:
        out[(day >= lo) & (day <= hi)] = float(val)
    if np.isnan(out).any():
        raise ValueError("tacrolimus target undefined for some days")
    return out


def residuals(rng_white, rng_ar, d_pat, d_day, f_ar: float, tau: float, t_df: float) -> np.ndarray:
    """Unit-SD residuals: sqrt(1 - f) * white + sqrt(f) * Ornstein-Uhlenbeck sampled at the draws.

    Draws must be sorted by (patient, day). white ~ N(0, 1), or Student-t(t_df) scaled to SD 1.
    """
    n = len(d_pat)
    if t_df > 0:
        if t_df <= 2:
            raise ValueError("t_df must exceed 2 (finite variance)")
        white = rng_white.standard_t(t_df, n) * np.sqrt((t_df - 2.0) / t_df)
    else:
        white = rng_white.normal(0.0, 1.0, n)
    if f_ar <= 0:
        return white
    z = rng_ar.normal(0.0, 1.0, n)
    ou = z.copy()
    if n:
        first = np.ones(n, bool)
        first[1:] = d_pat[1:] != d_pat[:-1]
        start = np.flatnonzero(first)
        pos = np.arange(n) - np.repeat(start, np.diff(np.append(start, n)))
        for j in range(1, int(pos.max()) + 1):
            idx = np.flatnonzero(pos == j)
            rho = np.exp(-(d_day[idx] - d_day[idx - 1]) / float(tau))
            ou[idx] = rho * ou[idx - 1] + np.sqrt(1.0 - rho ** 2) * z[idx]
    return np.sqrt(1.0 - f_ar) * white + np.sqrt(f_ar) * ou


def triggered_diagnosis(rng, ec: dict, d_pat, d_day, cr, event, event_day, prodrome_len, n: int, n_b: int = 3):
    """Diagnosis day under creatinine-triggered and protocol biopsies (event patients).

    Returns (day, how): how = 0 natural diagnosis, 1 for-cause biopsy after a triggering draw,
    2 protocol biopsy. Random draws are made for all n patients (stable streams).
    """
    delay = rng.integers(int(ec["trigger_delay_min"]), int(ec["trigger_delay_max"]) + 1, n)
    protocol = rng.random(n) < float(ec["protocol_biopsy_fraction"])
    day = event_day.astype(float).copy()
    how = np.zeros(n, np.int8)
    if not event.any():
        return event_day.copy(), how
    onset = event_day - prodrome_len
    logcr = np.log(cr)
    start = np.searchsorted(d_pat, np.arange(n), side="left")
    pos = np.arange(len(d_pat)) - start[d_pat]
    cnt = np.bincount(d_pat, minlength=n)
    nb = np.minimum(cnt, n_b)
    base = np.full(n, np.nan)
    sums = np.bincount(d_pat[pos < n_b], weights=logcr[pos < n_b], minlength=n)
    ok = nb > 0
    base[ok] = sums[ok] / nb[ok]
    trig = (event[d_pat] & (pos >= n_b) & (d_day >= onset[d_pat]) & (d_day <= event_day[d_pat] - 1)
            & (logcr >= np.log(float(ec["trigger_ratio"])) + base[d_pat]))
    first = np.full(n, np.inf)
    np.minimum.at(first, d_pat[trig], d_day[trig].astype(float))
    t_trig = first + delay
    pday = float(ec["protocol_biopsy_day"])
    t_prot = np.where(protocol & event & (onset <= pday) & (pday < event_day), pday, np.inf)
    use_trig = event & (t_trig < day) & (t_trig <= t_prot)
    use_prot = event & ~use_trig & (t_prot < day)
    day = np.where(use_trig, t_trig, np.where(use_prot, t_prot, day))
    how[use_trig], how[use_prot] = 1, 2
    return np.where(event, np.floor(day), -1).astype(np.int64), how


# --------------------------------------------------------------------------- main
def generate_cohort(cfg: dict, seedseq: np.random.SeedSequence, n_patients: int,
                    n_events: int | None = None, prevalence: float | None = None,
                    max_events_kept: int | None = None, max_nonevents_kept: int | None = None,
                    pid_offset: int = 0) -> Cohort:
    """Generate one cohort.

    Development cohort: pass ``n_events`` (exact K). Test cohort: pass ``prevalence`` and
    optional caps on kept event / non-event patients; capped groups are sub-sampled at
    random and carry inverse-sampling weights so weighted metrics estimate the population.
    """
    (rng_pat, rng_evt, rng_sel, rng_tim, rng_sch,
     rng_exc, rng_noise, rng_tac, rng_ret) = [np.random.default_rng(s) for s in seedseq.spawn(9)]
    rng_rec, rng_ar, rng_dx = [np.random.default_rng(s) for s in seedseq.spawn(3)]   # review arms only
    pc, mc, sc = cfg["patients"], cfg["measurement"], cfg["schedule"]
    tc, ec, xc = cfg["tacrolimus"], cfg["events"], cfg["excursions"]
    N = int(n_patients)

    # ---- patient-level characteristics (all N; CRN-friendly) -----------------
    age = truncated_normal(rng_pat, pc["age_mean"], pc["age_sd"], pc["age_min"], pc["age_max"], N)
    female = rng_pat.random(N) >= pc["male_fraction"]
    log_base = truncated_normal(rng_pat, np.log(pc["baseline_median"]), pc["baseline_log_sd"],
                                np.log(pc["baseline_min"]), np.log(pc["baseline_max"]), N)
    drift = rng_pat.normal(0.0, pc["drift_sd_per_year"], N)
    ipv = sample_ipv(rng_pat, N, tc["ipv_edges"], tc["ipv_probs"])
    rr = np.where(ipv >= tc["high_ipv_threshold"], float(tc["high_ipv_rr"]), 1.0)
    rec_med = float(pc.get("recovery_median", 0.0))
    rec = rec_med * np.exp(rng_rec.normal(0.0, float(pc.get("recovery_log_sd", 0.5)), N)) if rec_med > 0 else None

    # ---- event occurrence ------------------------------------------------------
    if n_events is not None:
        prevalence = n_events / N
    if prevalence is None:
        raise ValueError("pass n_events (development) or prevalence (test)")
    frac_high = high_ipv_fraction(tc)
    p0 = solve_p0(float(prevalence), frac_high, float(tc["high_ipv_rr"]))
    p_event = 1.0 - (1.0 - p0) ** rr
    if n_events is not None:
        event = exact_k(rng_evt, p_event, int(n_events))
    else:
        event = rng_evt.random(N) < p_event

    # ---- event timing and prodrome (drawn for all N, used for events) -----------
    lo_w, hi_w = (int(v) for v in ec["window"])
    scale = float(ec["timing_scale_days"])
    u = rng_tim.random(N)
    t_ev = lo_w - scale * np.log1p(-u * (1.0 - np.exp(-(hi_w - lo_w) / scale)))
    e_all = np.clip(np.floor(t_ev).astype(int), lo_w, hi_w)
    l_all = np.maximum(ec["prodrome_median_days"] * np.exp(rng_tim.normal(0.0, ec["prodrome_log_sd"], N)),
                       ec["prodrome_min_days"])
    r_all = ec["rise_median"] * np.exp(rng_tim.normal(0.0, ec["rise_log_sd"], N))
    sub_all = rng_tim.random(N) < ec["subclinical_fraction"]
    r_all = np.where(sub_all, 0.0, r_all)

    # ---- selection for evaluation cohorts ---------------------------------------
    keep = np.ones(N, dtype=bool)
    weight = np.ones(N)
    for mask, cap in ((event, max_events_kept), (~event, max_nonevents_kept)):
        idx = np.flatnonzero(mask)
        if cap is not None and len(idx) > cap:
            chosen = rng_sel.choice(idx, size=int(cap), replace=False)
            keep[idx] = False
            keep[chosen] = True
            weight[idx] = len(idx) / float(cap)
    kept = np.flatnonzero(keep)
    nk = len(kept)

    ev_k = event[kept]
    event_day = np.where(ev_k, e_all[kept], -1)
    prodrome_len = np.where(ev_k, l_all[kept], 0.0)
    rise = np.where(ev_k, r_all[kept], 0.0)
    end_day = np.where(ev_k, event_day - 1, FOLLOW_UP_END)
    triggered = ec.get("diagnosis", "exogenous") == "triggered"
    if triggered:
        # BJ E1: the existing single-generation observed-draw re-testing rule
        # can precede triggered diagnosis. The diagnosis censoring below removes
        # any generated draw at/after the earliest diagnosis. Preserve all other
        # generator paths and streams. Do not combine retesting with AR/tails.
        # draws are generated up to the latest possible diagnosis (presentation); cut after diagnosis below
        onset = event_day - prodrome_len
        latest = np.minimum(np.floor(onset + float(ec["presentation_factor"]) * prodrome_len), FOLLOW_UP_END)
        latest = np.where(ev_k, np.maximum(latest, event_day), -1).astype(np.int64)
        rise = np.where(ev_k, np.expm1(np.log1p(rise) * (latest - onset) / np.maximum(prodrome_len, 1e-12)), 0.0)
        prodrome_len = np.where(ev_k, latest - onset, 0.0)
        event_day = latest
        end_day = np.where(ev_k, event_day - 1, FOLLOW_UP_END)
    age_k, fem_k, lb_k, dr_k = age[kept], female[kept], log_base[kept], drift[kept]
    rec_k = rec[kept] if rec is not None else None
    ipv_k, rr_k, w_k = ipv[kept], rr[kept], weight[kept]

    # ---- draw schedule ----------------------------------------------------------
    base = base_schedule(sc["segments"][sc["frequency"]])
    days, spaced = schedule_days(rng_sch, nk, base, int(sc["jitter_days"]), int(sc["min_spacing_days"]))
    present = rng_sch.random(days.shape) >= float(sc["missing_rate"])
    valid = spaced & present & (days <= end_day[:, None])
    pat_mat = np.broadcast_to(np.arange(nk)[:, None], days.shape)
    d_pat = pat_mat[valid].astype(np.int64)
    d_day = days[valid].astype(np.int64)

    # ---- non-rejection excursions ------------------------------------------------
    years = (FOLLOW_UP_END - MONITOR_START) / 365.0
    nx = rng_exc.poisson(float(xc["rate_per_year"]) * years, nk)
    x_pat = np.repeat(np.arange(nk), nx).astype(np.int64)
    m = len(x_pat)
    x_onset = rng_exc.integers(MONITOR_START, FOLLOW_UP_END + 1, m).astype(np.int64)
    x_dur = rng_exc.integers(int(xc["duration_min"]), int(xc["duration_max"]) + 1, m).astype(np.int64)
    x_mag = xc["magnitude_median"] * np.exp(rng_exc.normal(0.0, xc["magnitude_log_sd"], m))

    def true_mu(qpat, qday):
        qkey = qpat * DAY_KEY + qday
        g = prodrome_offset(qpat, qday, event_day, prodrome_len, rise)
        c = excursion_offset(qkey, qday, x_pat, x_onset, x_dur, x_mag)
        mu_q = lb_k[qpat] + dr_k[qpat] * (qday - MONITOR_START) / 365.0 + g + c
        if rec_k is not None:
            mu_q = mu_q + np.log1p(rec_k[qpat]) * np.exp(-(qday - MONITOR_START) / float(pc["recovery_tau_days"]))
        return mu_q, g

    sigma = float(mc["sigma_w"])
    dp = int(mc["rounding_dp"])
    mu, g = true_mu(d_pat, d_day)
    f_ar, t_df = float(mc.get("ar_fraction", 0.0)), float(mc.get("t_df", 0))
    if f_ar == 0.0 and t_df == 0.0:
        eps = rng_noise.normal(0.0, sigma, len(mu))
    else:
        if sc["retest"]["enabled"]:
            raise NotImplementedError("autocorrelated / heavy-tailed noise is not combined with re-testing")
        eps = sigma * residuals(rng_noise, rng_ar, d_pat, d_day, f_ar, float(mc.get("ar_tau_days", 30.0)), t_df)
    cr = np.maximum(np.round(np.exp(mu + eps), dp), 0.10)
    retest = np.zeros(len(d_pat), dtype=bool)

    # ---- informative re-testing (arm R) ------------------------------------------
    rt = sc["retest"]
    if rt["enabled"] and len(d_pat):
        start = np.searchsorted(d_pat, np.arange(nk), side="left")
        stop = np.searchsorted(d_pat, np.arange(nk), side="right")
        pos = np.arange(len(d_pat)) - start[d_pat]
        nb = np.minimum(stop - start, 3)
        cum = np.concatenate([[0.0], np.cumsum(np.log(cr))])
        with np.errstate(invalid="ignore", divide="ignore"):
            base_mean = (cum[start + nb] - cum[start]) / nb
        trig = (pos >= 3) & (cr >= rt["ratio"] * np.exp(base_mean[d_pat]))
        delay = rng_ret.integers(int(rt["delay_min"]), int(rt["delay_max"]) + 1, len(d_pat))
        n_pat, n_day = d_pat[trig], d_day[trig] + delay[trig]
        ok = n_day <= end_day[n_pat]
        n_pat, n_day = n_pat[ok], n_day[ok]
        n_key = n_pat * DAY_KEY + n_day
        n_key, first = np.unique(n_key, return_index=True)
        n_pat, n_day = n_pat[first], n_day[first]
        fresh = ~np.isin(n_key, d_pat * DAY_KEY + d_day)
        n_pat, n_day = n_pat[fresh], n_day[fresh]
        if len(n_pat):
            n_mu, n_g = true_mu(n_pat, n_day)
            n_cr = np.maximum(np.round(np.exp(n_mu + rng_ret.normal(0.0, sigma, len(n_mu))), dp), 0.10)
            d_pat = np.concatenate([d_pat, n_pat])
            d_day = np.concatenate([d_day, n_day])
            mu = np.concatenate([mu, n_mu])
            g = np.concatenate([g, n_g])
            cr = np.concatenate([cr, n_cr])
            retest = np.concatenate([retest, np.ones(len(n_pat), dtype=bool)])
            order = np.argsort(d_pat * DAY_KEY + d_day, kind="stable")
            d_pat, d_day, mu, g, cr, retest = (a[order] for a in (d_pat, d_day, mu, g, cr, retest))

    egfr = ckd_epi_2021(cr, age_k[d_pat], fem_k[d_pat])

    # ---- tacrolimus troughs -------------------------------------------------------
    has_t = rng_tac.random(len(d_pat)) < float(tc["draw_prob"])
    t_pat, t_day = d_pat[has_t], d_day[has_t]
    target = tacrolimus_target(t_day, tc["targets"])
    s = np.sqrt(np.log1p(ipv_k[t_pat] ** 2))
    trough = target * np.exp(rng_tac.normal(-0.5 * s ** 2, s))
    trough = np.maximum(np.round(trough, int(tc["rounding_dp"])), 0.5)

    n_triggered = n_protocol = 0
    if triggered:
        new_e, how = triggered_diagnosis(rng_dx, ec, d_pat, d_day, cr, ev_k, event_day, prodrome_len, nk)
        cut = ev_k & (new_e < event_day)
        n_triggered, n_protocol = int((how == 1).sum()), int((how == 2).sum())
        if cut.any():
            onset = event_day - prodrome_len
            new_len = np.where(cut, new_e - onset, prodrome_len)
            with np.errstate(invalid="ignore", divide="ignore"):
                frac = np.where(prodrome_len > 0, new_len / np.maximum(prodrome_len, 1e-12), 1.0)
            rise = np.where(cut, np.expm1(np.log1p(rise) * frac), rise)
            prodrome_len = new_len
            event_day = np.where(cut, new_e, event_day)
            end_day = np.where(ev_k, event_day - 1, FOLLOW_UP_END)
            kd = d_day <= end_day[d_pat]
            d_pat, d_day, mu, cr, retest, egfr = (a[kd] for a in (d_pat, d_day, mu, cr, retest, egfr))
            g = prodrome_offset(d_pat, d_day, event_day, prodrome_len, rise)
            kt = t_day <= end_day[t_pat]
            t_pat, t_day, trough, target = (a[kt] for a in (t_pat, t_day, trough, target))

    meta = {
        "n_total": N, "n_events_total": int(event.sum()), "prevalence": float(prevalence),
        "p0": float(p0), "high_ipv_fraction": frac_high, "n_kept": int(nk),
        "n_events_kept": int(ev_k.sum()),
        "event_weight": float(w_k[ev_k][0]) if ev_k.any() else 1.0,
        "nonevent_weight": float(w_k[~ev_k][0]) if (~ev_k).any() else 1.0,
        "n_triggered": n_triggered, "n_protocol": n_protocol,
    }
    return Cohort(
        pid=(pid_offset + kept).astype(np.int64), age=age_k, female=fem_k, log_base=lb_k,
        drift=dr_k, ipv=ipv_k, rr=rr_k, event=ev_k, event_day=event_day.astype(np.int64),
        prodrome_len=prodrome_len, rise=rise, weight=w_k, end_day=end_day.astype(np.int64),
        d_pat=d_pat, d_day=d_day, d_cr=cr, d_logcr=np.log(cr), d_mu=mu, d_g=g, d_retest=retest,
        d_egfr=egfr, t_pat=t_pat, t_day=t_day, t_trough=trough, t_target=target,
        x_pat=x_pat, x_onset=x_onset, x_dur=x_dur, x_mag=x_mag, meta=meta)
