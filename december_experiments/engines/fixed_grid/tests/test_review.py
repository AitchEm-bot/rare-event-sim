"""Review-run additions (DECISIONS D14): generator arms, time-stratified AUROC, monitoring summaries,
supervised detectors."""
from __future__ import annotations

import numpy as np
import pytest

from conftest import cfg_with, smoke_with, toy_cohort
from restest import cusum as cs
from restest import detectors as D
from restest import generator as gen
from restest import metrics as M
from restest import monitoring as MON
from restest.data import dev_cohort, make_bundle


def big(over, n=20000, prev=0.05, seed=11):
    cfg = cfg_with(over)
    return gen.generate_cohort(cfg, np.random.SeedSequence(seed), n, prevalence=prev), cfg


def lag_corr(c, lo, hi):
    r = c.d_logcr - c.d_mu
    same = c.d_pat[1:] == c.d_pat[:-1]
    lag = np.diff(c.d_day)[same]
    m = (lag >= lo) & (lag <= hi)
    return np.corrcoef(r[:-1][same][m], r[1:][same][m])[0, 1]


# --------------------------------------------------------------------------- generator arms
def test_explicit_defaults_change_nothing():
    a, _ = big({}, n=3000)
    b, _ = big({"measurement": {"ar_fraction": 0.0, "t_df": 0}, "patients": {"recovery_median": 0.0},
                "events": {"diagnosis": "exogenous"}}, n=3000)
    for f in ("event_day", "d_day", "d_cr", "t_trough", "x_onset"):
        assert np.array_equal(getattr(a, f), getattr(b, f))


def test_autocorrelated_residuals():
    c, cfg = big({"measurement": {"ar_fraction": 0.5, "ar_tau_days": 30.0}})
    sd = float(np.std(c.d_logcr - c.d_mu))
    assert abs(sd - 0.07) < 0.004                      # rounding adds a little
    assert abs(lag_corr(c, 6, 8) - 0.5 * np.exp(-7 / 30)) < 0.04
    assert abs(lag_corr(c, 28, 32) - 0.5 * np.exp(-30 / 30)) < 0.04
    assert abs(lag_corr(big({})[0], 6, 8)) < 0.02


def test_heavy_tailed_residuals():
    c, _ = big({"measurement": {"t_df": 3}})
    r = c.d_logcr - c.d_mu
    assert abs(float(np.std(r)) - 0.07) < 0.01
    assert float(((r - r.mean()) ** 4).mean() / r.var() ** 2) > 10
    assert cs.sigma_hat(c) < 0.06                      # robust spread is smaller than the SD
    with pytest.raises(ValueError):
        gen.residuals(np.random.default_rng(1), np.random.default_rng(2), np.zeros(3, int), np.arange(3), 0.0, 30.0, 2.0)


def test_recovery_offset_decays_and_keeps_schedule():
    a, _ = big({}, n=4000)
    b, _ = big({"patients": {"recovery_median": 0.15, "recovery_tau_days": 30.0}}, n=4000)
    assert np.array_equal(a.d_day, b.d_day) and np.array_equal(a.event_day, b.event_day)
    off = b.d_mu - a.d_mu
    early, late = off[a.d_day <= 32], off[a.d_day >= 200]
    assert 0.10 < np.exp(np.median(early)) - 1 < 0.20
    assert np.all(off >= 0) and np.max(late) < 0.01


def test_triggered_diagnosis_rules():
    c, cfg = big({"events": {"diagnosis": "triggered"}})
    e, _ = big({})
    ec = cfg["events"]
    assert np.array_equal(c.event, e.event)
    assert np.all(c.d_day <= c.end_day[c.d_pat]) and np.all(c.t_day <= c.end_day[c.t_pat])
    assert c.meta["n_triggered"] > 0 and c.meta["n_protocol"] > 0
    onset = (e.event_day - e.prodrome_len)[e.event]
    # the rejection starts at the same day, and lasts at most presentation_factor x L
    assert np.allclose((c.event_day - c.prodrome_len)[c.event], onset)
    assert np.all(c.prodrome_len[c.event] <= ec["presentation_factor"] * e.prodrome_len[e.event] + 1)
    # same log-linear slope as the natural prodrome
    slope_c = np.log1p(c.rise[c.event]) / c.prodrome_len[c.event]
    slope_e = np.log1p(e.rise[e.event]) / e.prodrome_len[e.event]
    assert np.allclose(slope_c, slope_e)
    # every trigger-diagnosed event has a qualifying draw 2-7 days before diagnosis, and none earlier
    base = cs.baseline_mean(c, 3)
    trig_seen = 0
    for i in np.flatnonzero(c.event):
        s, t = c.pat_start[i], c.pat_stop[i]
        days, y = c.d_day[s:t], c.d_logcr[s:t]
        pos = np.arange(t - s)
        q = (pos >= 3) & (days >= c.event_day[i] - c.prodrome_len[i]) & (y >= np.log(ec["trigger_ratio"]) + base[i])
        if q.any():
            gap = c.event_day[i] - days[q][0]
            assert gap <= ec["trigger_delay_max"]
            trig_seen += 1
    assert trig_seen >= c.meta["n_triggered"]


def test_timing_scale_flat_is_uniform():
    c, _ = big({"events": {"timing_scale_days": 1e6}})
    d = c.event_day[c.event]
    assert 180 < np.median(d) < 225 and d.min() >= 60 and d.max() <= 365


# --------------------------------------------------------------------------- stratified AUROC
def test_auroc_strat_matches_pair_counting():
    rng = np.random.default_rng(3)
    n = 300
    strata = rng.integers(0, 6, n)
    y = (rng.random(n) < 0.2).astype(float)
    s = np.round(rng.normal(size=n) + y, 1)          # ties
    w = rng.uniform(0.5, 2.0, n)
    num = den = 0.0
    for i in range(n):
        for j in range(n):
            if y[i] == 1 and y[j] == 0 and strata[i] == strata[j]:
                ww = w[i] * w[j]
                den += ww
                num += ww * (1.0 if s[i] > s[j] else 0.5 if s[i] == s[j] else 0.0)
    assert M.auroc_strat(y, s, strata, w) == pytest.approx(num / den, abs=1e-12)
    W = np.vstack([w, np.ones(n)])
    mat = M.auroc_strat_matrix(y, s, strata, W)
    assert mat[0] == pytest.approx(num / den, abs=1e-12)
    assert mat[1] == pytest.approx(M.auroc_strat(y, s, strata), abs=1e-12)


def test_auroc_strat_calendar_is_half():
    t = np.repeat(np.arange(56, 336, 7), 50)
    y = (np.random.default_rng(1).random(len(t)) < 0.1).astype(float)
    assert M.auroc_strat(y, -np.log(t), t) == 0.5
    m = M.landmark_metrics(y, -np.log(t), None, False, t)
    assert m["auroc_ts"] == 0.5


# --------------------------------------------------------------------------- monitoring summaries
def test_lead0_and_alarm_draws():
    cfg = cfg_with({})
    c = toy_cohort([[(30, 0), (37, 0), (44, 0), (100, .3), (110, .5)],
                    [(30, 0), (37, 0), (44, 0), (100, 0), (200, 0)],
                    [(30, 0), (37, 0), (44, 0), (150, 0)]],
                   event_day=[120, -1, 160], prodrome_len=[30, 0, 20], rise=[.6, 0, .3])
    alarm = np.zeros(len(c.d_pat), bool)
    alarm[3] = True                                  # patient 0, day 100: detected, lead 20
    alarm[8] = True                                  # patient 1, day 200: false alarm
    e = MON.evaluate(c, alarm, MON.episode_starts(c, alarm, "run"), "true", cfg)
    assert e["sens"] == 0.5
    assert e["lead0_mean"] == pytest.approx(10.0)    # (20 + 0) / 2
    expo = cs.exposure_years(c, 3).sum()
    assert e["alarm_draws_py"] == pytest.approx(2 / expo)


# --------------------------------------------------------------------------- detectors
@pytest.fixture(scope="module")
def dev():
    cfg = smoke_with({"cohort": {"n_patients": 80, "n_events": 8}})
    return make_bundle(dev_cohort(cfg, 1), cfg)


def test_detector_labels(dev):
    c, ck = dev.cohort, dev.ck
    e = c.event_day[ck.pat]
    y14 = D.det_labels(dev, "d14").astype(bool)
    yp = D.det_labels(dev, "prod").astype(bool)
    assert not y14[~c.event[ck.pat]].any() and not yp[~c.event[ck.pat]].any()
    ev = c.event[ck.pat]
    assert np.array_equal(y14[ev], (e - ck.t)[ev] <= 14)          # draws end the day before diagnosis
    assert np.array_equal(yp[ev], (ck.t >= e - c.prodrome_len[ck.pat])[ev])
    assert y14.sum() > 0 and yp.sum() > 0


@pytest.mark.parametrize("det", [D.Detector("lr", "d14"), D.Detector("hyb", "prod", False),
                                 D.Detector("lgbm", "d14", False)], ids=lambda d: d.name)
def test_detector_trains_on_training_patients_only(det, dev, monkeypatch):
    seen = {}
    real = D.tune_and_fit

    def spy(factory, grid, X, y, w, pat, pat_event, inner_k, rng):
        seen["pat"] = np.asarray(pat).copy()
        seen["ncol"] = X.shape[1]
        return real(factory, grid, X, y, w, pat, pat_event, inner_k, rng)

    monkeypatch.setattr(D, "tune_and_fit", spy)
    mask = np.zeros(dev.cohort.n, bool)
    mask[::2] = True
    st = det.fit(dev, mask, np.random.default_rng(0))
    assert mask[seen["pat"]].all()
    full = 7 if det.learner == "hyb" else dev.ck.X.shape[1]
    assert seen["ncol"] == full - (0 if det.calendar else 1)
    s = det.check_scores(st, dev)
    assert np.isfinite(s[dev.ck.draw_idx]).all()
    assert np.isnan(np.delete(s, dev.ck.draw_idx)).all()


def test_detector_records_layout(dev):
    from restest.data import test_bundle
    from restest.models import patient_folds
    cfg = dev.cfg
    test = test_bundle(cfg)
    rng = np.random.default_rng(5)
    fp = patient_folds(np.arange(dev.cohort.n), dev.cohort.event, 5, rng)
    recs = D.detector_records(D.Detector("lr", "d14"), dev, test, cfg, fp, rng)
    strategies = {r["strategy"] for r in recs}
    assert {"mon_true", "mon_cv", "mon_apparent", "refr30@0.5", "true", "cv", "apparent"} <= strategies
    sens = [r for r in recs if r["strategy"] == "mon_true" and r["metric"] == "sens"]
    assert len(sens) == 1 and 0 <= sens[0]["value"] <= 1
    burden = [r for r in recs if r["strategy"] == "mon_cv" and r["metric"] == "burden_py"][0]["value"]
    assert burden <= cfg["analysis"]["fa_target_per_year"] + 1e-9
