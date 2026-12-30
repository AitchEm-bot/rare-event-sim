"""Supervised models with tuning strictly inside the training data (PLAN.md §4.2).

Tuning uses inner patient-level folds (stratified by patient event status) and the
weighted log-loss pooled over the inner validation folds. No class weighting: it
destroys calibration (LEARNINGS.md §3.6). Degenerate training sets (one class) fall
back to a constant model, and the fall-back is recorded.
"""
from __future__ import annotations

import warnings

import numpy as np
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

EPS = 1e-6


def patient_folds(patients: np.ndarray, event_flag: np.ndarray, k: int, rng) -> np.ndarray:
    """Fold id for each patient; event and non-event patients dealt round-robin after shuffling."""
    patients = np.asarray(patients)
    fold = np.empty(len(patients), dtype=np.int64)
    offset = 0
    for grp in (True, False):
        idx = np.flatnonzero(np.asarray(event_flag, bool) == grp)
        idx = idx[rng.permutation(len(idx))]
        fold[idx] = (np.arange(len(idx)) + offset) % k
        offset = (offset + len(idx)) % k
    return fold


def stratified_split(patients: np.ndarray, event_flag: np.ndarray, test_fraction: float, rng):
    """Boolean test mask over patients, stratified by event status (>=1 event each side if possible)."""
    patients = np.asarray(patients)
    test = np.zeros(len(patients), dtype=bool)
    for grp in (True, False):
        idx = np.flatnonzero(np.asarray(event_flag, bool) == grp)
        if len(idx) == 0:
            continue
        n_test = int(round(test_fraction * len(idx)))
        if grp and len(idx) >= 2:
            n_test = min(max(n_test, 1), len(idx) - 1)
        test[rng.choice(idx, size=n_test, replace=False)] = True
    return test


class ConstantModel:
    def __init__(self, p: float):
        self.p = float(np.clip(p, EPS, 1 - EPS))
        self.degenerate = True

    def predict(self, X) -> np.ndarray:
        return np.full(len(X), self.p)


class SkWrap:
    def __init__(self, est):
        self.est = est
        self.degenerate = False

    def predict(self, X) -> np.ndarray:
        return self.est.predict_proba(X)[:, 1]


def make_lr_sklearn(C: float, max_iter: int = 2000):
    """Reference implementation (scikit-learn); FastLR reproduces it (tests/test_models.py)."""
    return Pipeline([
        ("impute", SimpleImputer(strategy="median", add_indicator=True)),
        ("scale", StandardScaler()),
        ("lr", LogisticRegression(C=C, max_iter=max_iter)),
    ])


class FastLR:
    """Median imputation (+ missing indicators for columns with missing values in training)
    -> standardisation -> L2-penalised logistic regression, i.e. make_lr_sklearn(), solved by
    damped Newton iterations instead of lbfgs (same objective; exact to ~1e-10 rather than
    lbfgs' 1e-4 tolerance; ~10-20x faster on these small, low-dimensional problems).

    Objective (scikit-learn's): C * sum_i w_i * logloss_i + 0.5 * ||beta||^2, intercept free.
    Imputation and scaling statistics are unweighted, as in the scikit-learn pipeline, where
    sample weights reach only the classifier.
    """

    def __init__(self, C: float = 1.0, max_iter: int = 100, tol: float = 1e-10):
        self.C, self.max_iter, self.tol = float(C), int(max_iter), float(tol)

    def _design(self, X):
        X = np.asarray(X, float)
        miss = np.isnan(X)
        Xf = np.where(miss, self.med_, X)
        if len(self.ind_):
            Xf = np.column_stack([Xf, miss[:, self.ind_].astype(float)])
        Z = (Xf - self.mean_) / self.scale_
        Z[:, self.const_] = 0.0
        return Z

    @staticmethod
    def _sig_and_softplus(eta):
        """sigmoid(eta) and log(1 + exp(eta)), overflow-free, sharing one exp."""
        e = np.exp(-np.abs(eta))
        p = np.where(eta >= 0, 1.0 / (1.0 + e), e / (1.0 + e))
        return p, np.log1p(e) + np.maximum(eta, 0.0)

    def fit(self, X, y, sample_weight=None):
        X = np.asarray(X, float)
        y = np.asarray(y, float)
        w = np.ones(len(y)) if sample_weight is None else np.asarray(sample_weight, float)
        miss = np.isnan(X)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(X, axis=0)
        self.med_ = np.where(np.isnan(med), 0.0, med)
        self.ind_ = np.flatnonzero(miss.any(axis=0))
        Xf = np.where(miss, self.med_, X)
        if len(self.ind_):
            Xf = np.column_stack([Xf, miss[:, self.ind_].astype(float)])
        self.mean_ = Xf.mean(axis=0)
        sd = Xf.std(axis=0)
        self.const_ = sd <= 1e-12 * np.maximum(1.0, np.abs(self.mean_))
        self.scale_ = np.where(self.const_, 1.0, sd)
        Z = (Xf - self.mean_) / self.scale_
        Z[:, self.const_] = 0.0
        A = np.column_stack([np.ones(len(Z)), Z])
        k = A.shape[1]
        pen = np.ones(k)
        pen[0] = 0.0
        C = self.C
        ybar = float(np.clip((w * y).sum() / w.sum(), 1e-12, 1 - 1e-12))
        beta = np.zeros(k)
        beta[0] = np.log(ybar / (1 - ybar))

        def objective(b):
            eta = A @ b
            p, sp = self._sig_and_softplus(eta)
            return C * float(np.sum(w * (sp - y * eta))) + 0.5 * float(np.sum(pen * b * b)), p

        f, p = objective(beta)
        self.n_iter_ = 0
        for it in range(self.max_iter):
            g = C * (A.T @ (w * (p - y))) + pen * beta
            Hm = C * (A.T * (w * p * (1 - p))) @ A + np.diag(pen)
            try:
                step = np.linalg.solve(Hm + 1e-12 * np.eye(k), g)
            except np.linalg.LinAlgError:
                step = np.linalg.lstsq(Hm, g, rcond=None)[0]
            t, dec = 1.0, float(g @ step)
            while True:
                nb = beta - t * step
                fn, pn = objective(nb)
                if fn <= f - 1e-4 * t * dec or t < 1e-10:
                    break
                t *= 0.5
            if fn > f:                      # no further decrease possible (converged to rounding)
                break
            beta, f, p = nb, fn, pn
            self.n_iter_ = it + 1
            if np.max(np.abs(t * step)) < self.tol * max(1.0, float(np.max(np.abs(beta)))):
                break
        self.intercept_ = float(beta[0])
        self.coef_ = beta[1:]
        self.classes_ = np.array([0, 1])
        return self

    def predict_proba(self, X):
        p, _ = self._sig_and_softplus(self.intercept_ + self._design(X) @ self.coef_)
        return np.column_stack([1 - p, p])


def make_lr(C: float, max_iter: int = 2000):
    return FastLR(C=C)


def make_lgbm(params: dict, cfg_lgbm: dict, seed: int):
    import lightgbm as lgb
    return lgb.LGBMClassifier(
        objective="binary", num_leaves=int(params["num_leaves"]),
        n_estimators=int(params["n_estimators"]), learning_rate=float(cfg_lgbm["learning_rate"]),
        min_child_samples=int(cfg_lgbm["min_child_samples"]), subsample=float(cfg_lgbm["subsample"]),
        subsample_freq=1, colsample_bytree=float(cfg_lgbm["colsample_bytree"]),
        reg_lambda=float(cfg_lgbm["reg_lambda"]), n_jobs=1, verbose=-1,
        random_state=int(seed), deterministic=True, force_row_wise=True)


def _fit(est, X, y, w):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if isinstance(est, Pipeline):
            est.fit(X, y, lr__sample_weight=w)
        else:
            est.fit(X, y, sample_weight=w)
    return est


def weighted_logloss_sum(y, p, w) -> float:
    p = np.clip(p, EPS, 1 - EPS)
    return float(-(w * (y * np.log(p) + (1 - y) * np.log(1 - p))).sum())


def tune_and_fit(factory, grid: list, X, y, w, pat, pat_event, inner_k: int, rng):
    """Return (model, chosen_params). factory(params) -> unfitted estimator."""
    y = np.asarray(y, float)
    w = np.asarray(w, float)
    if y.sum() == 0 or y.sum() == len(y):
        return ConstantModel((w * y).sum() / w.sum()), None
    if len(grid) == 1:
        return SkWrap(_fit(factory(grid[0]), X, y, w)), grid[0]
    upat = np.unique(pat)
    fold_u = patient_folds(upat, pat_event[upat], inner_k, rng)
    fold = fold_u[np.searchsorted(upat, pat)]
    losses = np.zeros(len(grid))
    wsum = 0.0
    groups = _staged_groups(grid)
    for f in range(inner_k):
        tr, va = fold != f, fold == f
        if not va.any():
            continue
        ytr = y[tr]
        wsum += float(w[va].sum())
        if ytr.sum() == 0 or ytr.sum() == len(ytr):
            p = np.full(int(va.sum()), (w[tr] * ytr).sum() / w[tr].sum())
            losses += weighted_logloss_sum(y[va], p, w[va])
            continue
        if groups is None:
            for i, params in enumerate(grid):
                p = SkWrap(_fit(factory(params), X[tr], ytr, w[tr])).predict(X[va])
                losses[i] += weighted_logloss_sum(y[va], p, w[va])
        else:
            # boosting is sequential and seeded per iteration: the first n trees of the largest
            # model ARE the n-tree model (tests/test_models.py), so fit once per group
            for members in groups:
                big = max(members, key=lambda i: int(grid[i]["n_estimators"]))
                est = _fit(factory(grid[big]), X[tr], ytr, w[tr])
                for i in members:
                    p = est.predict_proba(X[va], num_iteration=int(grid[i]["n_estimators"]))[:, 1]
                    losses[i] += weighted_logloss_sum(y[va], p, w[va])
    best, best_loss = grid[0], np.inf
    for i, params in enumerate(grid):           # first minimum in grid order
        loss = losses[i] / wsum if wsum > 0 else np.inf
        if loss < best_loss - 1e-12:
            best, best_loss = params, loss
    return SkWrap(_fit(factory(best), X, y, w)), best


def _staged_groups(grid):
    """Index groups of tree-boosting configurations that differ only in n_estimators."""
    if not all(isinstance(p, dict) and "n_estimators" in p for p in grid):
        return None
    groups: dict = {}
    for i, p in enumerate(grid):
        key = tuple(sorted((k, v) for k, v in p.items() if k != "n_estimators"))
        groups.setdefault(key, []).append(i)
    return list(groups.values())
