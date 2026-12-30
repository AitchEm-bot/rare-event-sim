"""FastLR reproduces the scikit-learn pipeline (median imputation + indicators -> scaling ->
L2 logistic regression) on realistic landmark data, with and without weights; LightGBM and
the constant fall-back behave."""
from __future__ import annotations

import numpy as np
import pytest

from restest import models as Mo
from restest.data import dev_cohort, make_bundle


def _sk(C, X, y, w):
    est = Mo.make_lr_sklearn(C, max_iter=100_000)
    est.set_params(lr__tol=1e-12)
    est.fit(X, y, lr__sample_weight=w)
    return est.predict_proba(X)[:, 1], est


@pytest.fixture(scope="module")
def landmark_data(smoke_cfg):
    b = make_bundle(dev_cohort(smoke_cfg, 3), smoke_cfg)
    inst = b.lm[30]
    return inst.X, inst.label.astype(float)


@pytest.mark.parametrize("C", [0.01, 0.1, 1.0, 10.0])
def test_fastlr_matches_sklearn_on_landmarks(landmark_data, C):
    X, y = landmark_data
    assert np.isnan(X).any()                                  # exercises imputation + indicators
    w = np.ones(len(y))
    p_sk, _ = _sk(C, X, y, w)
    fl = Mo.FastLR(C).fit(X, y, sample_weight=w)
    p_fast = fl.predict_proba(X)[:, 1]
    np.testing.assert_allclose(p_fast, p_sk, rtol=2e-4, atol=1e-7)
    # same predictions on new data with a different missingness pattern
    Xn = X[::-1].copy()
    Xn[::7, 3] = np.nan
    _, est = _sk(C, X, y, w)
    np.testing.assert_allclose(fl.predict_proba(Xn)[:, 1], est.predict_proba(Xn)[:, 1], rtol=2e-4, atol=1e-7)


def test_fastlr_weighted_and_calendar_case():
    rng = np.random.default_rng(0)
    n = 4000
    t = rng.uniform(56, 335, n)
    X = np.log(t / 100.0)[:, None]
    y = (rng.random(n) < 0.02 * np.exp(-(t - 56) / 150)).astype(float)
    w = rng.choice([1.0, 3.0], n)
    for C in (1e4, 0.5):
        p_sk, _ = _sk(C, X, y, w)
        p_fast = Mo.FastLR(C).fit(X, y, sample_weight=w).predict_proba(X)[:, 1]
        np.testing.assert_allclose(p_fast, p_sk, rtol=2e-4, atol=1e-8)


def test_fastlr_constant_and_all_missing_columns():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(500, 4))
    X[:, 1] = 3.0                                            # constant
    X[:, 2] = np.nan                                         # all missing
    y = (rng.random(500) < 1 / (1 + np.exp(-X[:, 0]))).astype(float)
    p_sk, _ = _sk(1.0, X, y, np.ones(500))
    fl = Mo.FastLR(1.0).fit(X, y)
    np.testing.assert_allclose(fl.predict_proba(X)[:, 1], p_sk, rtol=2e-4, atol=1e-8)
    assert np.all(np.isfinite(fl.coef_))


def test_tune_and_fit_degenerate_and_single_grid():
    y = np.zeros(50)
    X = np.random.default_rng(0).normal(size=(50, 3))
    m, p = Mo.tune_and_fit(lambda C: Mo.make_lr(C), [1.0], X, y, np.ones(50), np.arange(50),
                           np.zeros(50, bool), 3, np.random.default_rng(0))
    assert getattr(m, "degenerate", False) and p is None
    assert np.all(m.predict(X) == pytest.approx(1e-6))


def test_lgbm_deterministic(landmark_data):
    X, y = landmark_data
    cfg = {"learning_rate": 0.05, "min_child_samples": 20, "subsample": 0.8, "colsample_bytree": 0.8,
           "reg_lambda": 1.0}
    a = Mo._fit(Mo.make_lgbm({"num_leaves": 7, "n_estimators": 100}, cfg, 11), X, y, np.ones(len(y)))
    b = Mo._fit(Mo.make_lgbm({"num_leaves": 7, "n_estimators": 100}, cfg, 11), X, y, np.ones(len(y)))
    np.testing.assert_array_equal(a.predict_proba(X), b.predict_proba(X))


def test_lgbm_staged_tuning_equals_separate_fits(smoke_cfg):
    """Fitting the largest n_estimators once and truncating gives the same choice and losses."""
    b = make_bundle(dev_cohort(smoke_cfg, 2), smoke_cfg)
    inst = b.lm[30]
    X, y, pat, ev = inst.X, inst.label.astype(float), inst.pat, b.cohort.event
    mc = smoke_cfg["models"]["lgbm"]
    grid = [{"num_leaves": 3, "n_estimators": 30}, {"num_leaves": 3, "n_estimators": 80},
            {"num_leaves": 7, "n_estimators": 30}, {"num_leaves": 7, "n_estimators": 80}]
    factory = lambda p: Mo.make_lgbm(p, mc, 123)
    w = np.ones(len(y))
    model, best = Mo.tune_and_fit(factory, grid, X, y, w, pat, ev, 3, np.random.default_rng(9))
    # reference: separate fit per configuration, same inner folds
    upat = np.unique(pat)
    fold = Mo.patient_folds(upat, ev[upat], 3, np.random.default_rng(9))[np.searchsorted(upat, pat)]
    ref = []
    for params in grid:
        loss = 0.0
        for f in range(3):
            tr, va = fold != f, fold == f
            p = Mo.SkWrap(Mo._fit(factory(params), X[tr], y[tr], w[tr])).predict(X[va])
            loss += Mo.weighted_logloss_sum(y[va], p, w[va])
        ref.append(loss)
    assert best == grid[int(np.argmin(ref))]
    final = Mo.SkWrap(Mo._fit(factory(best), X, y, w)).predict(X)
    np.testing.assert_array_equal(model.predict(X), final)
