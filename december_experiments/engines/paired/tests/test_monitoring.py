"""Monitoring frame: episodes, detection windows, false alarms per patient-year, lead time,
label-free threshold calibration."""
from __future__ import annotations

import numpy as np
import pytest

from conftest import toy_cohort
from restest import monitoring as MON


def _weekly(n, start=30):
    return [(start + 7 * i, 0.0) for i in range(n)]


@pytest.fixture()
def cfg(base_cfg):
    return base_cfg


def test_episode_starts_run_vs_each():
    c = toy_cohort([_weekly(5), _weekly(3)])
    alarm = np.array([0, 1, 1, 0, 1, 1, 1, 0], bool)
    np.testing.assert_array_equal(MON.episode_starts(c, alarm, "each"), alarm)
    # run mode: a new patient starts a new run even if the previous patient's last draw alarmed
    np.testing.assert_array_equal(MON.episode_starts(c, alarm, "run"), [0, 1, 0, 0, 1, 1, 0, 0])


def test_windows(cfg):
    c = toy_cohort([_weekly(25), _weekly(48)], event_day=[200, -1], prodrome_len=[14.0, 0.0], rise=[0.3, 0.0])
    ws, we = MON.window_bounds(c, "study", cfg)
    assert (ws[0], we[0]) == (170, 199) and ws[1] == -1
    ws, we = MON.window_bounds(c, "true", cfg)
    assert (ws[0], we[0]) == (200 - 14 - 7, 199)


def test_evaluate_hand_computed(cfg):
    # patient 0: event day 200 (draws weekly from day 30 up to day 198); patient 1: non-event
    s0 = [(d, 0.0) for d in range(30, 200, 7)]
    s1 = [(d, 0.0) for d in range(30, 366, 7)]
    c = toy_cohort([s0, s1], event_day=[200, -1], prodrome_len=[14.0, 0.0], rise=[0.3, 0.0])
    alarm = np.zeros(len(c.d_pat), bool)
    i_det = np.flatnonzero((c.d_pat == 0) & (c.d_day == 191))[0]       # inside both windows
    i_fa = np.flatnonzero((c.d_pat == 1) & (c.d_day == 100))[0]
    alarm[[i_det, i_fa]] = True
    starts = MON.episode_starts(c, alarm, "run")
    out = MON.evaluate(c, alarm, starts, "study", cfg)
    assert out["sens"] == 1.0 and out["lead"] == 9.0 and out["n_detected"] == 1
    mstart = 44
    expo0, expo1 = (199 - mstart) / 365.25, (365 - mstart) / 365.25
    overlap0 = (199 - 170) / 365.25
    assert out["fa_py"] == pytest.approx(1.0 / (expo0 - overlap0 + expo1))
    assert out["burden_py"] == pytest.approx(2.0 / (expo0 + expo1))
    # an alarm before the window is false and does not detect
    alarm2 = np.zeros_like(alarm)
    alarm2[np.flatnonzero((c.d_pat == 0) & (c.d_day == 135))[0]] = True
    out2 = MON.evaluate(c, alarm2, MON.episode_starts(c, alarm2, "run"), "study", cfg)
    assert out2["sens"] == 0.0 and np.isnan(out2["lead"]) and out2["fa_py"] > 0


def test_weighted_sensitivity(cfg):
    s = [(d, 0.0) for d in range(30, 200, 7)]
    c = toy_cohort([s, s], event_day=[200, 200], prodrome_len=[14.0, 14.0], rise=[0.3, 0.3], weight=[1.0, 3.0])
    alarm = (c.d_pat == 1) & (c.d_day == 191)
    out = MON.evaluate(c, alarm, MON.episode_starts(c, alarm, "run"), "true", cfg)
    assert out["sens"] == pytest.approx(0.75)


def test_calibrate_threshold_hits_burden(cfg, base_cfg):
    from restest import generator as gen
    c = gen.generate_cohort(base_cfg, np.random.SeedSequence(3), 1500, prevalence=0.05)
    score = np.random.default_rng(0).normal(size=len(c.d_pat))
    score[c.d_pos < 3] = np.nan
    th = MON.calibrate_threshold(c, score, 0.5, cfg)
    rate = lambda t: MON.burden_rate(c, np.where(np.isfinite(score), score > t, False), "run", cfg)
    assert rate(th) <= 0.5
    assert rate(th - 0.01) > 0.5


def test_episode_starts_refractory():
    # patient 0 draws on days 30, 37, ..., patient 1 likewise
    c = toy_cohort([_weekly(12), _weekly(4)])
    alarm = np.zeros(16, bool)
    alarm[[3, 4, 9, 15]] = True        # days 51, 58 (7 d apart), 93 (35 d after 58); patient 1 day 51
    st = MON.episode_starts(c, alarm, "refractory30")
    np.testing.assert_array_equal(np.flatnonzero(st), [3, 9, 15])
    st14 = MON.episode_starts(c, alarm, "refractory3")
    np.testing.assert_array_equal(np.flatnonzero(st14), [3, 4, 9, 15])
    # 'run' would merge only consecutive draws: 3-4 merge, 9 new, 15 new (other patient)
    np.testing.assert_array_equal(np.flatnonzero(MON.episode_starts(c, alarm, "run")), [3, 9, 15])
    with pytest.raises(ValueError):
        MON.episode_starts(c, alarm, "bogus")
