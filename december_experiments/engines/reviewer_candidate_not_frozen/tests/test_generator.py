"""Generator: exact K, determinism, common random numbers, prodrome placement, schedule,
missingness, measurement noise, eGFR, tacrolimus IPV, test-cohort weights, re-testing."""
from __future__ import annotations

import numpy as np
import pytest

from conftest import cfg_with
from restest import data as D
from restest import generator as gen


def _gen(cfg, n, seed=1, **kw):
    return gen.generate_cohort(cfg, np.random.SeedSequence(seed), n, **kw)


@pytest.mark.parametrize("k", [1, 5, 10, 20, 40])
def test_exact_k_events(k):
    cfg = cfg_with({"cohort": {"n_events": k}})
    for rep in (1, 2, 3):
        c = D.dev_cohort(cfg, rep)
        assert c.n == 200
        assert c.n_events == k


def test_determinism_and_replicate_independence(base_cfg):
    a, b = D.dev_cohort(base_cfg, 7), D.dev_cohort(base_cfg, 7)
    for f in ("d_pat", "d_day", "d_logcr", "event_day", "t_trough", "x_onset"):
        np.testing.assert_array_equal(getattr(a, f), getattr(b, f))
    c = D.dev_cohort(base_cfg, 8)
    assert not np.array_equal(a.age, c.age)


def test_common_random_numbers_across_scenarios():
    """Same replicate, different scenario: patient characteristics are shared (CRN)."""
    c5 = D.dev_cohort(cfg_with({"cohort": {"n_events": 5}}), 11)
    c40 = D.dev_cohort(cfg_with({"cohort": {"n_events": 40}}), 11)
    p7 = D.dev_cohort(cfg_with({"cohort": {"n_events": 5}, "events": {"prodrome_median_days": 7.0}}), 11)
    for f in ("age", "female", "log_base", "drift", "ipv"):
        np.testing.assert_array_equal(getattr(c5, f), getattr(c40, f))
        np.testing.assert_array_equal(getattr(c5, f), getattr(p7, f))
    # prodrome arm changes only prodrome lengths: same events, same event days
    np.testing.assert_array_equal(c5.event, p7.event)
    np.testing.assert_array_equal(c5.event_day, p7.event_day)
    assert np.median(p7.prodrome_len[p7.event]) < np.median(c5.prodrome_len[c5.event])


def test_draw_layout_and_event_window(base_cfg):
    c = _gen(base_cfg, 3000, prevalence=0.10)
    assert np.all(np.diff(c.d_key) > 0)                      # strictly sorted (patient, day)
    assert c.d_day.min() >= gen.MONITOR_START and c.d_day.max() <= gen.FOLLOW_UP_END
    assert np.all(c.d_day <= c.end_day[c.d_pat])             # no draws on/after diagnosis
    ev = c.event
    lo, hi = base_cfg["events"]["window"]
    assert np.all((c.event_day[ev] >= lo) & (c.event_day[ev] <= hi))
    assert np.all(c.event_day[~ev] == -1) and np.all(c.end_day[~ev] == gen.FOLLOW_UP_END)
    assert np.all(c.end_day[ev] == c.event_day[ev] - 1)
    # event timing: front-loaded (truncated exponential, scale 100 d)
    assert np.median(c.event_day[ev]) < 160


def test_prodrome_placement(base_cfg):
    c = _gen(base_cfg, 4000, prevalence=0.10)
    g, dp, dd = c.d_g, c.d_pat, c.d_day
    assert np.all(g[~c.event[dp]] == 0.0)                    # only event patients
    e, L = c.event_day[dp], c.prodrome_len[dp]
    onset = e - L
    assert np.all(g[(c.event[dp]) & (dd <= onset)] == 0.0)   # nothing before onset
    inside = c.event[dp] & (dd > onset)
    assert np.all(g[inside] > 0.0)
    np.testing.assert_allclose(g[inside], np.log1p(c.rise[dp][inside]) * (dd[inside] - onset[inside]) / L[inside])
    assert np.all(g <= np.log1p(c.rise[dp]) + 1e-12)
    # monotone within patient
    same = dp[1:] == dp[:-1]
    assert np.all(np.diff(g)[same] >= -1e-12)
    # prodrome length and rise distributions near the configured medians
    assert abs(np.median(c.prodrome_len[c.event]) - 14.0) < 1.5
    assert abs(np.median(c.rise[c.event]) - 0.30) < 0.03


def test_measurement_noise_and_rounding(base_cfg):
    c = _gen(base_cfg, 3000, prevalence=0.05)
    resid = c.d_logcr - c.d_mu
    assert abs(resid.std() - 0.07) < 0.004
    np.testing.assert_allclose(c.d_cr, np.round(c.d_cr, 2))
    from restest.cusum import sigma_hat
    assert 0.06 < sigma_hat(c) < 0.085                       # robust estimate, excursions included


def test_kdigo_base_schedule(base_cfg):
    b = gen.base_schedule(base_cfg["schedule"]["segments"]["kdigo"])
    assert b[0] == 30 and np.all(np.diff(b) > 0)
    assert np.all(np.diff(b[b <= 90]) == 7)
    assert {91, 105, 181, 361} <= set(b.tolist())
    assert len(b) == 23


def test_missing_rate_is_mcar(base_cfg):
    c0 = _gen(cfg_with({"schedule": {"missing_rate": 0.0}}), 3000, seed=5, prevalence=0.05)
    c3 = _gen(cfg_with({"schedule": {"missing_rate": 0.30}}), 3000, seed=5, prevalence=0.05)
    n0 = np.bincount(c0.d_pat, minlength=c0.n)[~c0.event].sum()
    n3 = np.bincount(c3.d_pat, minlength=c3.n)[~c3.event].sum()
    assert abs(n3 / n0 - 0.70) < 0.01
    # same seed -> the 30%-missing draws are a subset of the complete schedule (CRN)
    k0 = set(zip(c0.d_pat.tolist(), c0.d_day.tolist()))
    assert set(zip(c3.d_pat.tolist(), c3.d_day.tolist())) <= k0


def test_frequency_arms_change_draw_counts():
    counts = {}
    for f in ("sparse", "kdigo", "intensive"):
        c = _gen(cfg_with({"schedule": {"frequency": f}}), 1000, seed=3, prevalence=0.05)
        counts[f] = np.bincount(c.d_pat, minlength=c.n)[~c.event].mean()
    assert counts["sparse"] < counts["kdigo"] < counts["intensive"]
    assert 18 < counts["kdigo"] < 21                          # ~19.3 draws per patient-year


def test_ckd_epi_2021_reference_values():
    # Inker et al. NEJM 2021; values computed by hand from the published equation
    assert gen.ckd_epi_2021(0.7, 50, True) == pytest.approx(105.30, abs=0.05)
    assert gen.ckd_epi_2021(1.4, 60, False) == pytest.approx(57.54, abs=0.05)
    assert gen.ckd_epi_2021(0.5, 30, True) > gen.ckd_epi_2021(0.7, 30, True)


def test_egfr_is_ckd_epi_of_observed_creatinine(base_cfg):
    c = _gen(base_cfg, 500, prevalence=0.05)
    re = gen.ckd_epi_2021(c.d_cr, c.age[c.d_pat], c.female[c.d_pat])
    np.testing.assert_allclose(re, c.d_egfr)


def test_ipv_bins_and_relative_risk(base_cfg):
    tc = base_cfg["tacrolimus"]
    assert gen.high_ipv_fraction(tc) == pytest.approx(0.186 + 0.087)
    rng = np.random.default_rng(0)
    ipv = gen.sample_ipv(rng, 200_000, tc["ipv_edges"], tc["ipv_probs"])
    share = np.histogram(ipv, bins=tc["ipv_edges"])[0] / len(ipv)
    np.testing.assert_allclose(share, np.asarray(tc["ipv_probs"]) / np.sum(tc["ipv_probs"]), atol=0.004)
    p0 = gen.solve_p0(0.05, 0.273, 2.4)
    assert (1 - 0.273) * p0 + 0.273 * (1 - (1 - p0) ** 2.4) == pytest.approx(0.05, abs=1e-12)


def test_ipv_raises_event_risk(base_cfg):
    c = _gen(base_cfg, 60_000, seed=9, prevalence=0.10)
    high = c.ipv >= 0.30
    np.testing.assert_array_equal(c.rr, np.where(high, 2.4, 1.0))
    ratio = c.event[high].mean() / c.event[~high].mean()
    assert 2.0 < ratio < 2.6
    c_null = _gen(cfg_with({"tacrolimus": {"high_ipv_rr": 1.0}}), 60_000, seed=9, prevalence=0.10)
    ratio0 = c_null.event[c_null.ipv >= 0.30].mean() / c_null.event[c_null.ipv < 0.30].mean()
    assert 0.9 < ratio0 < 1.1


def test_troughs(base_cfg):
    c = _gen(base_cfg, 2000, prevalence=0.05)
    assert set(zip(c.t_pat.tolist(), c.t_day.tolist())) <= set(zip(c.d_pat.tolist(), c.d_day.tolist()))
    assert c.t_trough.min() >= 0.5
    share = len(c.t_pat) / len(c.d_pat)
    assert abs(share - 0.70) < 0.02
    # observed CV tracks the patient's true IPV
    n = np.bincount(c.t_pat, minlength=c.n)
    rel = c.t_trough / c.t_target
    s1 = np.bincount(c.t_pat, rel, minlength=c.n)
    s2 = np.bincount(c.t_pat, rel ** 2, minlength=c.n)
    ok = n >= 8
    cv = np.sqrt((s2[ok] - s1[ok] ** 2 / n[ok]) / (n[ok] - 1)) / (s1[ok] / n[ok])
    assert np.corrcoef(cv, c.ipv[ok])[0, 1] > 0.6


def test_excursion_offset_half_sine():
    q_pat = np.zeros(6, np.int64)
    q_day = np.array([99, 100, 105, 110, 111, 120], np.int64)
    off = gen.excursion_offset(q_pat * gen.DAY_KEY + q_day, q_day, np.array([0]), np.array([100]),
                               np.array([10]), np.array([0.2]))
    np.testing.assert_allclose(off, [0, 0, np.log(1.2), 0, 0, 0], atol=1e-12)


def test_subclinical_fraction():
    c = _gen(cfg_with({"events": {"subclinical_fraction": 0.25}}), 40_000, seed=4, prevalence=0.10)
    assert abs(np.mean(c.rise[c.event] == 0.0) - 0.25) < 0.03
    assert np.all(c.d_g[c.rise[c.d_pat] == 0.0] == 0.0)


def test_retest_arm():
    cfg = cfg_with({"schedule": {"retest": {"enabled": True}}})
    c = _gen(cfg, 3000, seed=2, prevalence=0.10)
    assert c.d_retest.any()
    assert np.all(np.diff(c.d_key) > 0)
    assert np.all(c.d_day <= c.end_day[c.d_pat])
    # every re-test follows, within 3-7 days, an earlier draw of the same patient
    ri = np.flatnonzero(c.d_retest)
    prev_day = c.d_day[ri - 1]
    assert np.all(c.d_pat[ri - 1] == c.d_pat[ri])
    assert np.all((c.d_day[ri] - prev_day) <= 7)


def test_test_cohort_weights_estimate_population(base_cfg):
    cfg = cfg_with({"cohort": {"n_events": 10}})
    t = D.test_cohort(cfg)
    assert t.meta["n_events_kept"] <= cfg["test_cohort"]["max_events_kept"]
    assert t.n - t.n_events <= cfg["test_cohort"]["max_nonevents_kept"]
    prev = (t.weight * t.event).sum() / t.weight.sum()
    assert abs(prev - 0.05) < 0.004
    assert t.pid.min() >= D.TEST_PID_OFFSET
    dev = D.dev_cohort(cfg, 1)
    assert not set(dev.pid.tolist()) & set(t.pid.tolist())
