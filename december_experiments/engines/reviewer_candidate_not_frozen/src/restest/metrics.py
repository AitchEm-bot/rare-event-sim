"""Performance metrics: weighted, tie-safe, and vectorised over bootstrap weight matrices.

Instance weights carry the test cohort's inverse-sampling weights (1 in development data).
The patient-cluster bootstrap resamples PATIENTS: every instance of a drawn patient enters
with that patient's multiplicity, so correlated landmark rows travel together.
"""
from __future__ import annotations

import numpy as np

EPS = 1e-6


def _blocks(sorted_scores):
    """Start indices of tie blocks in an already-sorted score vector."""
    if len(sorted_scores) == 0:
        return np.zeros(0, dtype=np.int64)
    return np.concatenate([[0], np.flatnonzero(np.diff(sorted_scores) != 0) + 1])


def _auc_num_den(y, s, W):
    """Weighted concordant pairs (ties 1/2) and all positive-negative pairs, per row of W."""
    order = np.argsort(s, kind="mergesort")
    st = _blocks(s[order])
    Wo = W[:, order]
    pos = np.add.reduceat(Wo * y[order], st, axis=1)
    neg = np.add.reduceat(Wo * (1.0 - y[order]), st, axis=1)
    below = np.cumsum(neg, axis=1) - neg
    return (pos * (below + 0.5 * neg)).sum(axis=1), pos.sum(axis=1) * neg.sum(axis=1)


def auroc_matrix(y, s, W) -> np.ndarray:
    """AUROC for each row of weight matrix W [B, n]; ties count 1/2."""
    num, den = _auc_num_den(np.asarray(y, float), np.asarray(s, float), W)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def auroc_strat_matrix(y, s, strata, W) -> np.ndarray:
    """Time-stratified AUROC: concordance over positive-negative pairs from the SAME stratum (landmark
    day), i.e. the per-landmark AUROCs averaged with weights equal to their numbers of pairs. A score
    that depends on time alone (the calendar model) scores exactly 0.5."""
    y = np.asarray(y, float)
    s = np.asarray(s, float)
    strata = np.asarray(strata)
    num = np.zeros(W.shape[0])
    den = np.zeros(W.shape[0])
    for g in np.unique(strata):
        m = strata == g
        if y[m].min() == y[m].max():
            continue
        n_g, d_g = _auc_num_den(y[m], s[m], W[:, m])
        num += n_g
        den += d_g
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def ap_matrix(y, s, W) -> np.ndarray:
    """Average precision (step-wise, tie blocks as thresholds) for each row of W."""
    y = np.asarray(y, float)
    s = np.asarray(s, float)
    order = np.argsort(-s, kind="mergesort")
    st = _blocks(-s[order])
    Wo = W[:, order]
    tp = np.add.reduceat(Wo * y[order], st, axis=1)
    fp = np.add.reduceat(Wo * (1.0 - y[order]), st, axis=1)
    ctp, cfp = np.cumsum(tp, axis=1), np.cumsum(fp, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        prec = np.where(ctp + cfp > 0, ctp / (ctp + cfp), 0.0)
        total = ctp[:, -1] if ctp.shape[1] else np.zeros(W.shape[0])
        return np.where(total > 0, (tp * prec).sum(axis=1) / total, np.nan)


def brier_matrix(y, p, W) -> np.ndarray:
    y = np.asarray(y, float)
    p = np.asarray(p, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (W * (p - y) ** 2).sum(axis=1) / W.sum(axis=1)


def auroc(y, s, w=None) -> float:
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    return float(auroc_matrix(y, s, w[None, :])[0]) if len(y) else float("nan")


def auprc(y, s, w=None) -> float:
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    return float(ap_matrix(y, s, w[None, :])[0]) if len(y) else float("nan")


def auroc_strat(y, s, strata, w=None) -> float:
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    return float(auroc_strat_matrix(y, s, strata, w[None, :])[0]) if len(y) else float("nan")


def brier(y, p, w=None) -> float:
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    return float(brier_matrix(y, p, w[None, :])[0]) if len(y) else float("nan")


def logit(p):
    p = np.clip(np.asarray(p, float), EPS, 1 - EPS)
    return np.log(p / (1 - p))


def _irls(X, y, w, offset=None, iters=60, tol=1e-9):
    beta = np.zeros(X.shape[1])
    off = np.zeros(len(y)) if offset is None else offset
    for _ in range(iters):
        eta = X @ beta + off
        mu = 1.0 / (1.0 + np.exp(-eta))
        v = w * mu * (1 - mu)
        grad = X.T @ (w * (y - mu))
        hess = (X * v[:, None]).T @ X
        try:
            step = np.linalg.solve(hess + 1e-10 * np.eye(len(beta)), grad)
        except np.linalg.LinAlgError:
            return np.full(X.shape[1], np.nan)
        beta = beta + step
        if np.max(np.abs(step)) < tol:
            break
    return beta


def calibration(y, p, w=None) -> dict:
    """Calibration slope (logit recalibration) and calibration-in-the-large (offset model)."""
    y = np.asarray(y, float)
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    if len(y) == 0 or y.sum() == 0 or y.sum() == len(y):
        return {"slope": float("nan"), "citl": float("nan"), "oe": float("nan")}
    lp = logit(p)
    b = _irls(np.column_stack([np.ones(len(y)), lp]), y, w)
    a = _irls(np.ones((len(y), 1)), y, w, offset=lp)
    with np.errstate(invalid="ignore", divide="ignore"):
        oe = float((w * y).sum() / (w * np.clip(p, EPS, 1 - EPS)).sum())
    return {"slope": float(b[1]), "citl": float(a[0]), "oe": oe}


def landmark_metrics(y, s, w=None, probabilistic: bool = False, strata=None) -> dict:
    """strata (landmark day per row): adds the time-stratified AUROC 'auroc_ts'."""
    y = np.asarray(y, float)
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    prev = float((w * y).sum() / w.sum()) if len(y) else float("nan")
    out = {"auroc": auroc(y, s, w), "auprc": auprc(y, s, w), "prevalence": prev,
           "n_pos": float(y.sum()), "n": float(len(y))}
    if strata is not None:
        out["auroc_ts"] = auroc_strat(y, s, strata, w)
    if probabilistic:
        b = brier(y, s, w)
        b0 = prev * (1 - prev)
        out["brier"] = b
        out["sbrier"] = 1.0 - b / b0 if b0 > 0 else float("nan")
        out.update(calibration(y, s, w))
    return out


def patient_bootstrap_weights(groups, B: int, rng, base_w=None) -> np.ndarray:
    """[B, n_instances] weights = patient multiplicity (multinomial) x base weight."""
    uniq, inv = np.unique(groups, return_inverse=True)
    G = len(uniq)
    counts = rng.multinomial(G, np.full(G, 1.0 / G), size=B).astype(np.float32)
    W = counts[:, inv]
    if base_w is not None:
        W = W * np.asarray(base_w, np.float32)[None, :]
    return W


def bootstrap_ci(y, s, W, which: str, level: float = 0.95, strata=None):
    if which == "auroc_ts":
        vals = auroc_strat_matrix(y, s, strata, W)
    else:
        vals = {"auroc": auroc_matrix, "auprc": ap_matrix, "brier": brier_matrix}[which](y, s, W)
    vals = vals[np.isfinite(vals)]
    if len(vals) < 0.5 * W.shape[0]:
        return float("nan"), float("nan")
    a = (1 - level) / 2
    return float(np.quantile(vals, a)), float(np.quantile(vals, 1 - a))
