"""CUSUM and RCV rule: baseline/standardisation, exact reset recursion, observation indexing,
causality, null alarm-rate calibration on independent data, step detection."""
from __future__ import annotations

import numpy as np
import pytest

from conftest import cfg_with, replace_draws, toy_cohort
from restest import cusum as cs
from restest import generator as gen

SIG = 0.07


def _series(values, start=30, step=7):
    return [(start + step * i, float(v)) for i, v in enumerate(values)]


def test_baseline_and_standardisation():
    c = toy_cohort([_series([0.1, 0.2, 0.3, 0.5, 0.2])])
    assert cs.baseline_mean(c, 3)[0] == pytest.approx(0.2)
    p = cs.run(c, SIG, k=1.0, h=None, n_b=3)
    assert np.all(np.isnan(p.z[:3])) and np.all(p.s[:3] == 0)
    sd = SIG * np.sqrt(1 + 1 / 3)
    np.testing.assert_allclose(p.z[3:], [(0.5 - 0.2) / sd, 0.0], atol=1e-12)
    np.testing.assert_allclose(p.s[3:], [max(0, 0.3 / sd - 1), max(0, 0.3 / sd - 1 + 0 - 1)], atol=1e-12)


def test_reset_recursion_exact():
    """z = 3, k = 1, h = 5: S = 2, 4, 6 (alarm, reset), 2, 4, 6 (alarm) ..."""
    shift = 3 * SIG * np.sqrt(1 + 1 / 3)
    c = toy_cohort([_series([0, 0, 0] + [shift] * 9)])
    p = cs.run(c, SIG, k=1.0, h=5.0, n_b=3)
    assert np.flatnonzero(p.alarm).tolist() == [5, 8, 11]
    np.testing.assert_allclose(p.s[3:], 2.0 * np.arange(1, 10))       # non-reset statistic
    assert p.alarms_cum.tolist() == [0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3]


def test_observation_indexed_not_time_indexed():
    vals = [0, 0.02, -0.01, 0.15, 0.2, 0.1, 0.3]
    a = toy_cohort([_series(vals, step=7), _series(vals, step=30)])
    p = cs.run(a, SIG, k=1.0, h=2.0, n_b=3)
    n = len(vals)
    np.testing.assert_array_equal(p.s[:n], p.s[n:])
    np.testing.assert_array_equal(p.alarm[:n], p.alarm[n:])


def test_causality_future_values_do_not_change_past():
    rng = np.random.default_rng(0)
    vals = rng.normal(0, SIG, 15)
    vals2 = vals.copy()
    vals2[10:] += 1.0
    p1 = cs.run(toy_cohort([_series(vals)]), SIG, 1.0, 3.0)
    p2 = cs.run(toy_cohort([_series(vals2)]), SIG, 1.0, 3.0)
    np.testing.assert_array_equal(p1.s[:10], p2.s[:10])
    np.testing.assert_array_equal(p1.alarm[:10], p2.alarm[:10])
    assert not np.array_equal(p1.s[10:], p2.s[10:])


@pytest.fixture(scope="module")
def null_cohorts():
    """No events, no excursions, no drift: pure measurement noise around a stable baseline."""
    cfg = cfg_with({"excursions": {"rate_per_year": 0.0}, "patients": {"drift_sd_per_year": 0.0}})
    a = gen.generate_cohort(cfg, np.random.SeedSequence(101), 3000, prevalence=1e-9)
    b = gen.generate_cohort(cfg, np.random.SeedSequence(202), 3000, prevalence=1e-9)
    assert a.n_events == 0 and b.n_events == 0
    return a, b


def test_sigma_hat_recovers_noise_sd(null_cohorts):
    a, _ = null_cohorts
    assert cs.sigma_hat(a) == pytest.approx(0.07, abs=0.004)


def test_null_alarm_rate_calibrates_and_transfers(null_cohorts):
    a, b = null_cohorts
    sig = cs.sigma_hat(a)
    h = cs.calibrate_h(a, sig, 1.0, 0.5)
    rate = lambda c, hh: cs.run(c, sig, 1.0, hh).alarm.sum() / cs.exposure_years(c).sum()
    assert rate(a, h) <= 0.5
    assert rate(a, h - 0.02) > 0.5                       # smallest such h (bisection)
    assert rate(b, h) == pytest.approx(0.5, abs=0.12)    # independent null data


def test_step_change_is_detected(null_cohorts):
    a, _ = null_cohorts
    sig = cs.sigma_hat(a)
    h = cs.calibrate_h(a, sig, 1.0, 0.5)
    # +25% creatinine from day 200 onwards in every patient
    y = a.d_logcr + np.where(a.d_day >= 200, np.log(1.25), 0.0)
    b = replace_draws(a, a.d_pat, a.d_day, y)
    al = cs.run(b, sig, 1.0, h).alarm
    after = np.zeros(b.n, bool)
    np.logical_or.at(after, b.d_pat, al & (b.d_day >= 200) & (b.d_day <= 245))
    before = np.zeros(b.n, bool)
    np.logical_or.at(before, b.d_pat, al & (b.d_day >= 155) & (b.d_day < 200))
    assert after.mean() > 0.85
    assert before.mean() < 0.15


def test_calibrate_h_respects_patient_mask(null_cohorts):
    a, _ = null_cohorts
    sig = cs.sigma_hat(a)
    mask = np.zeros(a.n, bool)
    mask[: a.n // 2] = True
    h1 = cs.calibrate_h(a, sig, 1.0, 0.5, pat_mask=mask)
    # changing data of patients OUTSIDE the mask does not change h
    y = a.d_logcr + np.where(~mask[a.d_pat], 0.5, 0.0)
    b = replace_draws(a, a.d_pat, a.d_day, y)
    assert cs.calibrate_h(b, sig, 1.0, 0.5, pat_mask=mask) == h1


def test_rcv_scores():
    c = toy_cohort([_series([0, 0, 0, 0.2, 0.1, 0.2, 0.2])])
    s = cs.rcv_scores(c, 3)
    assert np.all(np.isnan(s[:3]))
    np.testing.assert_allclose(s[3:], [0.0, 0.1, 0.1, 0.2])


def test_score_at_and_window_max_match_brute_force(base_cfg):
    from restest.features import compute_features
    c = gen.generate_cohort(base_cfg, np.random.SeedSequence(5), 300, prevalence=0.1)
    rng = np.random.default_rng(1)
    pat = rng.integers(0, c.n, 400)
    t = rng.integers(30, 366, 400)
    _, end = compute_features(c, pat, t, base_cfg)
    v = rng.normal(size=len(c.d_pat))
    got = cs.score_at(v, c, end, pat, fill=-9.0)
    got_w = cs.window_max_score(v, c, end, pat, t, 30, fill=-9.0)
    for i in range(len(pat)):
        sel = np.flatnonzero((c.d_pat == pat[i]) & (c.d_day <= t[i]))
        assert got[i] == (v[sel[-1]] if len(sel) else -9.0)
        selw = sel[c.d_day[sel] >= t[i] - 30]
        assert got_w[i] == (v[selw].max() if len(selw) else -9.0)


def test_monitoring_start_and_exposure():
    c = toy_cohort([_series([0, 0, 0, 0]), _series([0, 0])], event_day=[200, -1])
    np.testing.assert_array_equal(cs.monitoring_start(c, 3), [44, -1])
    np.testing.assert_allclose(cs.exposure_years(c, 3), [(199 - 44) / 365.25, 0.0])
