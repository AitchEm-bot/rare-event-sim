"""Leakage tests (PLAN.md §5): a score made at time t may use draws with day <= t of the SAME
patient only, and never the outcome.

For every method, with a fitted state held fixed, we perturb the scored cohort and require the
scores to be unchanged:
  * value perturbation  - change every draw after day D
  * deletion            - delete every draw after day D
  * insertion           - insert extra draws after day D
  * event perturbation  - change event flags / days, keeping the draws
  * other patients      - change every draw of other patients
Negative controls show each test has power: perturbing a draw at or before t DOES change the
score (except for the calendar model, which only uses t).
"""
from __future__ import annotations

import numpy as np
import pytest

from conftest import replace_draws
from restest import methods as Mth
from restest import data as RD
from restest.data import dev_cohort, make_bundle
from restest.features import compute_features

H = 30
D = 180                      # perturbation day


@pytest.fixture(scope="module")
def setup(smoke_cfg):
    cfg = smoke_cfg
    dev = make_bundle(dev_cohort(cfg, 1), cfg)
    base = RD.test_cohort(cfg)
    rng = np.random.default_rng(0)
    states = {}
    all_idx = np.arange(len(dev.lm[H]))
    all_pat = np.ones(dev.cohort.n, bool)
    for name in cfg["methods"]:
        states[name] = Mth.get(name).fit(dev, H, all_idx, all_pat, rng)
    return cfg, base, states


def _scores(cfg, cohort, states):
    b = make_bundle(cohort, cfg)
    out = {}
    for name, st in states.items():
        m = Mth.get(name)
        out[name] = (m.predict_lm(st, b, H), m.check_scores(st, b) if m.monitors else None)
    return b, out


def _assert_unchanged(cfg, base, states, pert, lm_rows=None, draw_rows=None):
    b0, s0 = _scores(cfg, base, states)
    b1, s1 = _scores(cfg, pert, states)
    lm0, lm1 = b0.lm[H], b1.lm[H]
    keep0 = (lm0.t < D) if lm_rows is None else lm_rows(b0)
    keep1 = (lm1.t < D) if lm_rows is None else lm_rows(b1)
    np.testing.assert_array_equal(lm0.pat[keep0], lm1.pat[keep1])
    np.testing.assert_array_equal(lm0.t[keep0], lm1.t[keep1])
    d0 = (base.d_day < D) if draw_rows is None else draw_rows(base)
    d1 = (pert.d_day < D) if draw_rows is None else draw_rows(pert)
    for name in states:
        np.testing.assert_allclose(s0[name][0][keep0], s1[name][0][keep1], rtol=0, atol=1e-12,
                                   err_msg=f"{name}: landmark scores changed")
        if s0[name][1] is not None:
            a, c = s0[name][1][d0], s1[name][1][d1]
            np.testing.assert_array_equal(np.isnan(a), np.isnan(c))
            np.testing.assert_allclose(a[~np.isnan(a)], c[~np.isnan(c)], rtol=0, atol=1e-12,
                                       err_msg=f"{name}: check scores changed")


def test_future_value_perturbation(setup):
    cfg, base, states = setup
    y = base.d_logcr + np.where(base.d_day >= D, 0.7, 0.0)
    _assert_unchanged(cfg, base, states, replace_draws(base, base.d_pat, base.d_day, y))


def test_future_deletion(setup):
    cfg, base, states = setup
    keep = base.d_day < D
    pert = replace_draws(base, base.d_pat[keep], base.d_day[keep], base.d_logcr[keep])
    _assert_unchanged(cfg, base, states, pert)


def test_future_insertion(setup):
    cfg, base, states = setup
    rng = np.random.default_rng(1)
    new_pat = np.arange(base.n)
    new_day = np.full(base.n, D)                       # day D itself is excluded from comparisons
    clash = np.isin(new_pat * 1000 + new_day, base.d_pat * 1000 + base.d_day)
    new_pat, new_day = new_pat[~clash], new_day[~clash]
    ok = new_day <= base.end_day[new_pat]
    new_pat, new_day = new_pat[ok], new_day[ok]
    pert = replace_draws(base, np.concatenate([base.d_pat, new_pat]), np.concatenate([base.d_day, new_day]),
                         np.concatenate([base.d_logcr, rng.normal(1.5, 0.5, len(new_pat))]))
    _assert_unchanged(cfg, base, states, pert)


def test_event_perturbation(setup):
    """Scores must not read outcomes: flip event status/days, keep the draws identical."""
    cfg, base, states = setup
    ev = base.event.copy()
    ed = base.event_day.copy()
    non = np.flatnonzero(~ev)
    ev[non] = True
    ed[non] = 365                                       # beyond every landmark + horizon grid start
    yes = np.flatnonzero(base.event)
    ev[yes] = False
    ed[yes] = -1
    pert = replace_draws(base, base.d_pat, base.d_day, base.d_logcr, event=ev, event_day=ed,
                         prodrome_len=np.where(ev, 14.0, 0.0), rise=np.where(ev, 0.3, 0.0))
    # the risk sets differ (former events now stay at risk), so compare matched (pat, t) rows
    b0, s0 = _scores(cfg, base, states)
    b1, s1 = _scores(cfg, pert, states)
    k0 = b0.lm[H].pat * 1000 + b0.lm[H].t
    k1 = b1.lm[H].pat * 1000 + b1.lm[H].t
    common, i0, i1 = np.intersect1d(k0, k1, return_indices=True)
    assert len(common) > 0.9 * len(k0)
    for name in states:
        np.testing.assert_allclose(s0[name][0][i0], s1[name][0][i1], rtol=0, atol=1e-12, err_msg=name)
        if s0[name][1] is not None:
            np.testing.assert_array_equal(s0[name][1], s1[name][1])


def test_other_patients_do_not_leak(setup):
    cfg, base, states = setup
    odd = base.d_pat % 2 == 1
    y = base.d_logcr + np.where(odd, 0.5, 0.0)
    pert = replace_draws(base, base.d_pat, base.d_day, y)
    _assert_unchanged(cfg, base, states, pert,
                      lm_rows=lambda b: b.lm[H].pat % 2 == 0, draw_rows=lambda c: c.d_pat % 2 == 0)


def test_negative_control_past_perturbation_changes_scores(setup):
    cfg, base, states = setup
    # raise every draw in [D-40, D) : landmark scores at t in [D-40, D) must move for monitors/ML
    win = (base.d_day >= D - 40) & (base.d_day < D)
    y = base.d_logcr + np.where(win, 0.5, 0.0)
    pert = replace_draws(base, base.d_pat, base.d_day, y)
    b0, s0 = _scores(cfg, base, states)
    b1, s1 = _scores(cfg, pert, states)
    rows = (b0.lm[H].t >= D - 30) & (b0.lm[H].t < D)
    for name in states:
        diff = np.abs(s0[name][0][rows] - s1[name][0][rows])
        if name == "calendar":
            assert np.all(diff == 0)
        else:
            assert np.mean(diff > 1e-9) > 0.5, f"{name}: perturbing the past did not change scores"


def test_features_are_causal(smoke_cfg):
    cfg = smoke_cfg
    c = RD.test_cohort(cfg)
    rng = np.random.default_rng(3)
    pat = rng.integers(0, c.n, 2000)
    t = rng.integers(40, 300, 2000)
    X0, _ = compute_features(c, pat, t, cfg)
    y = c.d_logcr + rng.normal(0, 0.3, len(c.d_logcr))
    later = c.d_day > t.max()                       # nothing at or before any query time changes
    pert = replace_draws(c, c.d_pat, c.d_day, np.where(later, y, c.d_logcr))
    X1, _ = compute_features(pert, pat, t, cfg)
    np.testing.assert_array_equal(np.isnan(X0), np.isnan(X1))
    np.testing.assert_allclose(np.nan_to_num(X0), np.nan_to_num(X1), rtol=0, atol=1e-12)
    # per-row causality: perturb (or delete) only the queried patient's draws after t
    for i in range(60):
        fut = (c.d_pat == pat[i]) & (c.d_day > t[i])
        pv = replace_draws(c, c.d_pat, c.d_day, np.where(fut, y, c.d_logcr))
        pd_ = replace_draws(c, c.d_pat[~fut], c.d_day[~fut], c.d_logcr[~fut])
        for pc in (pv, pd_):
            Xi, _ = compute_features(pc, pat[i:i + 1], t[i:i + 1], cfg)
            np.testing.assert_allclose(np.nan_to_num(X0[i:i + 1]), np.nan_to_num(Xi), rtol=0, atol=1e-12)
        # negative control: the draw at/before t (if any) matters
        past = np.flatnonzero((c.d_pat == pat[i]) & (c.d_day <= t[i]))
        if len(past):
            yy = c.d_logcr.copy()
            yy[past[-1]] += 0.4
            Xn, _ = compute_features(replace_draws(c, c.d_pat, c.d_day, yy), pat[i:i + 1], t[i:i + 1], cfg)
            assert not np.allclose(np.nan_to_num(X0[i:i + 1]), np.nan_to_num(Xn))
