"""Metrics against scikit-learn (ties and weights), calibration recovery, cluster bootstrap."""
from __future__ import annotations

import numpy as np
import pytest
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score

from restest import metrics as M


@pytest.fixture(scope="module")
def data():
    rng = np.random.default_rng(42)
    n = 3000
    y = (rng.random(n) < 0.08).astype(float)
    s = np.round(rng.normal(y * 0.8, 1.0), 1)          # rounding creates many ties
    w = rng.choice([1.0, 2.5, 10.0], size=n)
    return y, s, w


def test_auroc_matches_sklearn(data):
    y, s, w = data
    assert M.auroc(y, s) == pytest.approx(roc_auc_score(y, s), abs=1e-12)
    assert M.auroc(y, s, w) == pytest.approx(roc_auc_score(y, s, sample_weight=w), abs=1e-12)


def test_auprc_matches_sklearn(data):
    y, s, w = data
    assert M.auprc(y, s) == pytest.approx(average_precision_score(y, s), abs=1e-12)
    assert M.auprc(y, s, w) == pytest.approx(average_precision_score(y, s, sample_weight=w), abs=1e-12)


def test_brier_matches_sklearn(data):
    y, _, w = data
    p = np.random.default_rng(1).random(len(y))
    assert M.brier(y, p, w) == pytest.approx(brier_score_loss(y, p, sample_weight=w), abs=1e-12)


def test_matrix_rows_equal_scalar_versions(data):
    y, s, w = data
    W = np.random.default_rng(3).random((4, len(y)))
    for b in range(4):
        assert M.auroc_matrix(y, s, W)[b] == pytest.approx(M.auroc(y, s, W[b]), abs=1e-12)
        assert M.ap_matrix(y, s, W)[b] == pytest.approx(M.auprc(y, s, W[b]), abs=1e-12)


def test_degenerate_cases():
    assert np.isnan(M.auroc(np.zeros(5), np.arange(5.0)))
    assert np.isnan(M.auprc(np.zeros(5), np.arange(5.0)))
    assert M.auroc(np.array([0, 1.0]), np.array([0.5, 0.5])) == 0.5
    assert M.auroc(np.array([0, 1.0]), np.array([0.1, 0.9])) == 1.0


def test_calibration_recovers_slope_and_intercept():
    rng = np.random.default_rng(7)
    n = 200_000
    lp = rng.normal(-3, 1, n)
    y = (rng.random(n) < 1 / (1 + np.exp(-lp))).astype(float)
    ok = M.calibration(y, 1 / (1 + np.exp(-lp)))
    assert ok["slope"] == pytest.approx(1.0, abs=0.03)
    assert ok["citl"] == pytest.approx(0.0, abs=0.03)
    assert ok["oe"] == pytest.approx(1.0, abs=0.03)
    over = M.calibration(y, 1 / (1 + np.exp(-(2 * lp + 3))))   # overfit-looking predictions
    assert over["slope"] == pytest.approx(0.5, abs=0.03)
    shifted = M.calibration(y, 1 / (1 + np.exp(-(lp + 1))))     # systematic over-prediction
    assert shifted["citl"] < -0.8 and shifted["oe"] < 0.5


def test_landmark_metrics_scaled_brier():
    y = np.array([0, 0, 0, 1.0])
    p = np.full(4, 0.25)
    m = M.landmark_metrics(y, p, None, probabilistic=True)
    assert m["sbrier"] == pytest.approx(0.0, abs=1e-12)
    assert m["prevalence"] == 0.25


def test_patient_bootstrap_weights_move_patients_together():
    groups = np.array([5, 5, 5, 9, 9, 11, 2, 2])
    W = M.patient_bootstrap_weights(groups, 500, np.random.default_rng(0))
    for g in np.unique(groups):
        cols = W[:, groups == g]
        assert np.all(cols == cols[:, :1])
    # each row draws exactly G patients
    uniq_first = [np.flatnonzero(groups == g)[0] for g in np.unique(groups)]
    np.testing.assert_array_equal(W[:, uniq_first].sum(axis=1), 4)


def test_bootstrap_ci_covers_estimate(data):
    y, s, _ = data
    groups = np.arange(len(y)) // 3
    W = M.patient_bootstrap_weights(groups, 400, np.random.default_rng(2))
    lo, hi = M.bootstrap_ci(y, s, W, "auroc")
    assert lo < M.auroc(y, s) < hi
    assert 0.02 < hi - lo < 0.15
