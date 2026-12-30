"""Patient-level splitting: folds and splits are stratified and disjoint; CV fits never see
test-fold patients; tuning folds inside training data are patient-level (sentinel)."""
from __future__ import annotations

import numpy as np
import pytest

from restest import evaluation as E
from restest import models as Mo
from restest.data import dev_cohort, make_bundle


@pytest.mark.parametrize("n,k_ev,k", [(200, 5, 5), (200, 40, 5), (60, 5, 3), (101, 7, 5)])
def test_patient_folds_balanced_and_stratified(n, k_ev, k):
    ev = np.zeros(n, bool)
    ev[:k_ev] = True
    fold = Mo.patient_folds(np.arange(n), ev, k, np.random.default_rng(0))
    sizes = np.bincount(fold, minlength=k)
    assert sizes.max() - sizes.min() <= 1
    ev_sizes = np.bincount(fold[ev], minlength=k)
    assert ev_sizes.max() - ev_sizes.min() <= 1


def test_stratified_split():
    ev = np.zeros(200, bool)
    ev[:5] = True
    for seed in range(20):
        te = Mo.stratified_split(np.arange(200), ev, 0.30, np.random.default_rng(seed))
        assert 1 <= te[ev].sum() <= 4
        assert abs(te.mean() - 0.30) < 0.02
    ev2 = np.zeros(200, bool)
    ev2[:2] = True
    te = Mo.stratified_split(np.arange(200), ev2, 0.30, np.random.default_rng(1))
    assert te[ev2].sum() == 1                                  # one event on each side


@pytest.fixture(scope="module")
def dev(smoke_cfg):
    return make_bundle(dev_cohort(smoke_cfg, 1), smoke_cfg)


class Spy:
    """Fake method recording what fit() and predict_lm() receive."""
    name, probabilistic, monitors, mode = "spy", True, False, "run"

    def __init__(self):
        self.fits, self.preds = [], []

    def fit(self, dev, H, inst_idx, pat_mask, rng):
        self.fits.append((np.asarray(inst_idx).copy(), pat_mask.copy()))
        return {"id": len(self.fits) - 1}

    def predict_lm(self, state, b, H, idx=None):
        idx = np.arange(len(b.lm[H])) if idx is None else np.asarray(idx)
        self.preds.append((state["id"], idx.copy()))
        return np.random.default_rng(len(self.preds)).random(len(idx))


def test_cv_oof_patient_disjoint(dev):
    spy = Spy()
    inst = dev.lm[30]
    fold_pat = Mo.patient_folds(np.arange(dev.cohort.n), dev.cohort.event, 5, np.random.default_rng(0))
    oof, *_ = E.cv_oof(spy, dev, 30, fold_pat, np.random.default_rng(1))
    assert np.all(np.isfinite(oof))                            # every row predicted exactly once
    seen = np.zeros(len(inst), int)
    for (sid, pidx) in spy.preds:
        tr_idx, mask = spy.fits[sid]
        tr_pat, te_pat = set(inst.pat[tr_idx].tolist()), set(inst.pat[pidx].tolist())
        assert not tr_pat & te_pat
        assert not mask[inst.pat[pidx]].any()                  # label-free stats exclude test fold
        assert mask[inst.pat[tr_idx]].all()
        seen[pidx] += 1
    assert np.all(seen == 1)


def test_landmark_eval_split_and_bootstrap_are_patient_level(dev, smoke_cfg):
    class SpyLR(Spy):
        name = "lr"            # enables the repeated-CV and Harrell-bootstrap strategies

    spy = SpyLR()
    E.landmark_eval(spy, dev, dev, 30, smoke_cfg, np.random.default_rng(0), primary=True)
    inst = dev.lm[30]
    v = smoke_cfg["validation"]
    n_cv = v["outer_folds"]
    assert len(spy.fits) >= 1 + 1 + n_cv + v["repeated_cv"] * n_cv + 1   # apparent, split, cv, rcv, boot
    for tr_idx, mask in spy.fits:
        pats = np.unique(inst.pat[tr_idx])
        # a fit receives ALL rows of each of its patients (patients travel whole)
        assert np.isin(np.flatnonzero(np.isin(inst.pat, pats)), tr_idx).all()
        assert mask[pats].all()


def test_tuning_sentinel_inner_folds_are_patient_level(monkeypatch):
    """X carries the patient id in column 0; every inner fit/predict pair must use disjoint patients."""
    rng = np.random.default_rng(0)
    n_pat, rows = 60, 8
    pat = np.repeat(np.arange(n_pat), rows)
    pat_event = np.zeros(n_pat, bool)
    pat_event[:10] = True
    y = (pat_event[pat] & (rng.random(len(pat)) < 0.5)).astype(float)
    X = np.column_stack([pat, rng.normal(size=len(pat))]).astype(float)
    log = []
    real_fit, real_pred = Mo._fit, Mo.SkWrap.predict

    def fit_spy(est, Xf, yf, wf):
        log.append(("fit", set(Xf[:, 0].astype(int).tolist())))
        return real_fit(est, Xf, yf, wf)

    def pred_spy(self, Xp):
        log.append(("pred", set(Xp[:, 0].astype(int).tolist())))
        return real_pred(self, Xp)

    monkeypatch.setattr(Mo, "_fit", fit_spy)
    monkeypatch.setattr(Mo.SkWrap, "predict", pred_spy)
    Mo.tune_and_fit(lambda C: Mo.make_lr(C), [0.1, 1.0], X, y, np.ones(len(y)), pat, pat_event, 3, rng)
    pairs = [(log[i][1], log[i + 1][1]) for i in range(len(log) - 1)
             if log[i][0] == "fit" and log[i + 1][0] == "pred"]
    assert len(pairs) == 6                                      # 2 params x 3 inner folds
    for tr, va in pairs:
        assert not tr & va
    assert log[-1][0] == "fit" and log[-1][1] == set(range(n_pat))   # final refit on all training data


def test_tuning_receives_only_training_patients(monkeypatch, dev, smoke_cfg):
    import restest.methods as Mth
    allowed, bad = {}, []
    real_tune, real_fit = Mth.tune_and_fit, Mth.LR.fit

    def tune_spy(factory, grid, X, y, w, pat, pat_event, inner_k, rng):
        if not set(np.unique(pat).tolist()) <= allowed["set"]:
            bad.append(1)
        return real_tune(factory, grid, X, y, w, pat, pat_event, inner_k, rng)

    def fit_spy(self, d, H, inst_idx, pat_mask, rng):
        allowed["set"] = set(np.flatnonzero(pat_mask).tolist())
        return real_fit(self, d, H, inst_idx, pat_mask, rng)

    monkeypatch.setattr(Mth, "tune_and_fit", tune_spy)
    monkeypatch.setattr(Mth.LR, "fit", fit_spy)
    fold_pat = Mo.patient_folds(np.arange(dev.cohort.n), dev.cohort.event, 3, np.random.default_rng(0))
    E.cv_oof(Mth.get("lr"), dev, 30, fold_pat, np.random.default_rng(1))
    assert not bad
