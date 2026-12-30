"""Internal-validation strategies vs the truth, for one method in one replicate.

Landmark frame (PLAN.md §4.4), per method and horizon H:
  apparent   fit on all development patients, evaluate on the same rows (resubstitution)
  split      one stratified 70/30 patient split; tune+fit on 70%, evaluate on 30%
  cv         5-fold patient-level CV (nested tuning): pooled OOF metric + cluster-bootstrap CI
  cv_fold    mean of the per-fold metrics + t(K-1) interval
  rcv        5 x repeated 5-fold CV, mean of pooled metrics          (selected methods)
  boot       Harrell optimism-corrected bootstrap (all steps refit)   (selected methods)
  true       the FINAL model (fitted on all development data) scored on the test cohort

Monitoring frame (primary horizon): alarm thresholds calibrated label-free to the target
alarm burden; internal (study window) vs true (prodrome-locked window) sensitivity,
false alarms/patient-year and lead time; AMOC points for several burden targets.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from . import metrics as M
from . import monitoring as MON
from .data import Bundle
from .models import patient_folds, stratified_split

LM_METRICS = ["auroc", "auprc", "auroc_ts"]          # auroc_ts: time-stratified (within landmark day; D14)
PROB_METRICS = ["brier", "sbrier", "slope", "citl", "oe"]
CI_METRICS = ["auroc", "auprc", "brier", "auroc_ts"]


def _rec(H, method, strategy, metric, value, true=np.nan, true_alt=np.nan, lo=np.nan, hi=np.nan):
    return {"horizon": int(H), "method": method, "strategy": strategy, "metric": metric,
            "value": float(value) if value is not None else np.nan, "true": float(true),
            "true_alt": float(true_alt), "ci_lo": float(lo), "ci_hi": float(hi)}


def _metric_names(method):
    return LM_METRICS + (PROB_METRICS if method.probabilistic else [])


def _ci(y, s, groups, B, rng, metric_list, base_w=None, strata=None):
    W = M.patient_bootstrap_weights(groups, B, rng, base_w)
    return {m: M.bootstrap_ci(y, s, W, m, strata=strata) for m in metric_list}


def cv_oof(method, dev: Bundle, H: int, fold_pat: np.ndarray, rng, want_checks: bool = False):
    """Out-of-fold landmark scores (+ per-fold states, OOF per-draw check scores/alarms)."""
    inst = dev.lm[H]
    k = int(fold_pat.max()) + 1
    oof = np.full(len(inst), np.nan)
    states, fold_metrics = [], []
    oof_ck = np.full(len(dev.cohort.d_pat), np.nan) if want_checks else None
    oof_al = np.zeros(len(dev.cohort.d_pat), bool) if want_checks else None
    for f in range(k):
        te_pat = fold_pat == f
        tr_idx = np.flatnonzero(~te_pat[inst.pat])
        te_idx = np.flatnonzero(te_pat[inst.pat])
        st = method.fit(dev, H, tr_idx, ~te_pat, rng)
        states.append(st)
        oof[te_idx] = method.predict_lm(st, dev, H, te_idx)
        yf = inst.label[te_idx]
        fold_metrics.append(M.landmark_metrics(yf, oof[te_idx], None, method.probabilistic, inst.t[te_idx]))
        if want_checks:
            draws = te_pat[dev.cohort.d_pat]
            if method.name == "cusum":
                oof_al[draws] = method.alarms(st, dev, st["h"])[draws]
            else:
                oof_ck[draws] = method.check_scores(st, dev)[draws]
    return oof, states, fold_metrics, oof_ck, oof_al


def landmark_eval(method, dev: Bundle, test: Bundle, H: int, cfg: dict, rng, primary: bool):
    """Records for one method/horizon, plus artefacts needed for monitoring and ranking."""
    v = cfg["validation"]
    inst, tinst = dev.lm[H], test.lm[H]
    y = inst.label.astype(float)
    prob = method.probabilistic
    names = _metric_names(method)
    recs = []
    strategies = set(["apparent", "split", "cv"] if not primary
                     else ["apparent", "split", "cv", "rcv", "boot"])
    all_idx = np.arange(len(inst))
    all_pat = np.ones(dev.cohort.n, bool)

    # ---- final model: apparent + truth -----------------------------------------
    st_all = method.fit(dev, H, all_idx, all_pat, rng)
    m_app = M.landmark_metrics(y, method.predict_lm(st_all, dev, H), None, prob, inst.t)
    m_true = M.landmark_metrics(tinst.label, method.predict_lm(st_all, test, H), tinst.weight, prob, tinst.t)
    for m in names:
        recs.append(_rec(H, method.name, "true", m, m_true[m]))
        recs.append(_rec(H, method.name, "apparent", m, m_app[m], true=m_true[m]))
    recs.append(_rec(H, method.name, "true", "prevalence", m_true["prevalence"]))
    recs.append(_rec(H, method.name, "apparent", "n_pos", m_app["n_pos"]))

    # ---- single split ---------------------------------------------------------------
    upat = np.arange(dev.cohort.n)
    te_pat = stratified_split(upat, dev.cohort.event, float(v["split_test_fraction"]), rng)
    tr_idx = np.flatnonzero(~te_pat[inst.pat])
    te_idx = np.flatnonzero(te_pat[inst.pat])
    st_sp = method.fit(dev, H, tr_idx, ~te_pat, rng)
    s_sp = method.predict_lm(st_sp, dev, H, te_idx)
    m_sp = M.landmark_metrics(y[te_idx], s_sp, None, prob, inst.t[te_idx])
    cis = _ci(y[te_idx], s_sp, inst.pat[te_idx], int(v["ci_bootstrap_B"]), rng,
              [m for m in CI_METRICS if m in names], strata=inst.t[te_idx])
    m_sp_true = (M.landmark_metrics(tinst.label, method.predict_lm(st_sp, test, H), tinst.weight, prob, tinst.t)
                 if primary else {})
    for m in names:
        lo, hi = cis.get(m, (np.nan, np.nan))
        recs.append(_rec(H, method.name, "split", m, m_sp[m], true=m_true[m],
                         true_alt=m_sp_true.get(m, np.nan), lo=lo, hi=hi))
    recs.append(_rec(H, method.name, "split", "n_pos", m_sp["n_pos"]))

    # ---- 5-fold CV ------------------------------------------------------------------
    k = int(v["outer_folds"])
    fold_pat = patient_folds(upat, dev.cohort.event, k, rng)
    want_ck = primary and method.monitors
    oof, states, fms, oof_ck, oof_al = cv_oof(method, dev, H, fold_pat, rng, want_ck)
    m_cv = M.landmark_metrics(y, oof, None, prob, inst.t)
    cis = _ci(y, oof, inst.pat, int(v["ci_bootstrap_B"]), rng, [m for m in CI_METRICS if m in names],
              strata=inst.t)
    for m in names:
        lo, hi = cis.get(m, (np.nan, np.nan))
        recs.append(_rec(H, method.name, "cv", m, m_cv[m], true=m_true[m], lo=lo, hi=hi))
        vals = np.array([fm[m] for fm in fms], float)
        vals = vals[np.isfinite(vals)]
        if len(vals) >= 2:
            half = stats.t.ppf(0.975, len(vals) - 1) * vals.std(ddof=1) / np.sqrt(len(vals))
            recs.append(_rec(H, method.name, "cv_fold", m, vals.mean(), true=m_true[m],
                             lo=vals.mean() - half, hi=vals.mean() + half))
        else:
            recs.append(_rec(H, method.name, "cv_fold", m, vals.mean() if len(vals) else np.nan,
                             true=m_true[m]))
        recs.append(_rec(H, method.name, "cv_fold", f"{m}_n_defined", float(len(vals))))

    # ---- repeated CV ------------------------------------------------------------------
    if "rcv" in strategies and method.name in v["repeated_cv_methods"]:
        per = {m: [] for m in names}
        for _ in range(int(v["repeated_cv"])):
            fp = patient_folds(upat, dev.cohort.event, k, rng)
            o, *_ = cv_oof(method, dev, H, fp, rng, False)
            mm = M.landmark_metrics(y, o, None, prob, inst.t)
            for m in names:
                per[m].append(mm[m])
        for m in names:
            recs.append(_rec(H, method.name, "rcv", m, np.nanmean(per[m]), true=m_true[m]))

    # ---- Harrell optimism bootstrap ---------------------------------------------------------
    if "boot" in strategies and method.name in v["bootstrap_methods"]:
        order = np.argsort(inst.pat, kind="stable")
        starts = np.searchsorted(inst.pat[order], upat, side="left")
        stops = np.searchsorted(inst.pat[order], upat, side="right")
        opt = {m: [] for m in names}
        for _ in range(int(v["bootstrap_B"])):
            pats = rng.integers(0, dev.cohort.n, dev.cohort.n)
            idx_b = np.concatenate([order[starts[p]:stops[p]] for p in pats])
            yb = y[idx_b]
            if yb.sum() == 0:
                continue
            mask_b = np.zeros(dev.cohort.n, bool)
            mask_b[pats] = True
            st_b = method.fit(dev, H, idx_b, mask_b, rng)
            app_b = M.landmark_metrics(yb, method.predict_lm(st_b, dev, H, idx_b), None, prob, inst.t[idx_b])
            tst_b = M.landmark_metrics(y, method.predict_lm(st_b, dev, H), None, prob, inst.t)
            for m in names:
                opt[m].append(app_b[m] - tst_b[m])
        for m in names:
            o = np.array(opt[m], float)
            o = o[np.isfinite(o)]
            val = m_app[m] - o.mean() if len(o) else np.nan
            recs.append(_rec(H, method.name, "boot", m, val, true=m_true[m]))

    art = {"st_all": st_all, "oof": oof, "oof_ck": oof_ck, "oof_al": oof_al, "states": states,
           "fold_pat": fold_pat, "auroc_cv": m_cv["auroc"], "auroc_true": m_true["auroc"],
           "auprc_cv": m_cv["auprc"], "auprc_true": m_true["auprc"]}
    return recs, art


MON_KEYS = ["sens", "fa_py", "lead", "burden_py", "lead0_mean", "alarm_draws_py"]


def monitoring_eval(method, dev: Bundle, test: Bundle, H: int, cfg: dict, art: dict, rng):
    """Monitoring-frame records for one method (primary horizon artefacts)."""
    a = cfg["analysis"]
    target = float(a["fa_target_per_year"])
    st_all = art["st_all"]
    mode = method.mode
    recs = []

    def ev(b, alarm, kind, pat_mask=None):
        return MON.evaluate(b.cohort, alarm, MON.episode_starts(b.cohort, alarm, mode), kind, cfg, pat_mask)

    if method.name == "cusum":
        h_all = st_all["h"]
        al_app = method.alarms(st_all, dev, h_all)
        al_cv = art["oof_al"]
        al_test = method.alarms(st_all, test, h_all)
        amoc_thr = {t: method.h_for(st_all, dev, t) for t in a["fa_targets_amoc"]}
    elif method.name == "rcv":
        s_dev = method.check_scores(st_all, dev)
        s_test = method.check_scores(st_all, test)
        thr = st_all["fixed"]
        al_app = np.where(np.isfinite(s_dev), s_dev > thr, False)
        al_cv = al_app
        al_test = np.where(np.isfinite(s_test), s_test > thr, False)
        amoc_thr = {t: MON.calibrate_threshold(dev.cohort, s_dev, t, cfg) for t in a["fa_targets_amoc"]}
    else:
        s_app = method.check_scores(st_all, dev)
        s_oof = art["oof_ck"]
        thr_app = MON.calibrate_threshold(dev.cohort, s_app, target, cfg)
        thr_cv = MON.calibrate_threshold(dev.cohort, s_oof, target, cfg)
        al_app = np.where(np.isfinite(s_app), s_app > thr_app, False)
        al_cv = np.where(np.isfinite(s_oof), s_oof > thr_cv, False)
        s_test = method.check_scores(st_all, test)
        al_test = np.where(np.isfinite(s_test), s_test > thr_cv, False)
        amoc_thr = {t: MON.calibrate_threshold(dev.cohort, s_oof, t, cfg) for t in a["fa_targets_amoc"]}

    t_true = ev(test, al_test, "true")
    t_study = ev(test, al_test, "study")
    for key in MON_KEYS:
        recs.append(_rec(H, method.name, "mon_true", key, t_true[key], true_alt=t_study[key]))
    for strat, al in (("mon_apparent", al_app), ("mon_cv", al_cv)):
        e = ev(dev, al, "study")
        for key in MON_KEYS:
            recs.append(_rec(H, method.name, strat, key, e[key], true=t_true[key], true_alt=t_study[key]))
        recs.append(_rec(H, method.name, strat, "n_detected", e["n_detected"]))

    for tgt, thr in amoc_thr.items():
        if method.name == "cusum":
            al = method.alarms(st_all, test, thr)
        else:
            s = s_test
            al = np.where(np.isfinite(s), s > thr, False)
        e = ev(test, al, "true")
        es = ev(test, al, "study")
        for key in MON_KEYS:
            recs.append(_rec(H, method.name, f"amoc@{tgt:g}", key, e[key], true_alt=es[key]))
    return recs
