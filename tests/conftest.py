"""Shared fixtures: configurations, small generated cohorts, and hand-built toy cohorts."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C            # noqa: E402
from restest import generator as gen       # noqa: E402


@pytest.fixture(scope="session")
def base_cfg():
    s = {"name": "test_base", "block": "test", "n_sim": 1, "horizons": [30]}
    return C.scenario_config(s, C.load_base())


@pytest.fixture(scope="session")
def smoke_cfg():
    return C.smoke_config()


def cfg_with(overrides: dict, horizons=(30,), name: str = "test_variant") -> dict:
    """base.yaml + overrides (strict merge) as a scenario configuration."""
    s = {"name": name, "block": "test", "n_sim": 1, "horizons": list(horizons), "overrides": overrides}
    return C.scenario_config(s, C.load_base())


def smoke_with(overrides: dict, name: str = "smoke_variant") -> dict:
    """smoke.yaml configuration + further overrides."""
    spec = C.load_yaml(C.CONFIG_DIR / "smoke.yaml")
    base = C.deep_merge(C.load_base(), spec.get("overrides", {}))
    scen = dict(spec["scenario"], name=name, overrides=overrides)
    return C.scenario_config(scen, base)


def toy_cohort(series, event_day=None, prodrome_len=None, rise=None, weight=None,
               troughs=None, age=50.0, female=False) -> gen.Cohort:
    """Cohort from explicit per-patient draws: series = [[(day, log_cr), ...], ...].

    event_day[i] = -1 for non-event patients. Draws must lie on days <= end_day.
    troughs = [[(day, trough, target), ...], ...] (optional).
    """
    n = len(series)
    event_day = np.full(n, -1, np.int64) if event_day is None else np.asarray(event_day, np.int64)
    event = event_day >= 0
    prodrome_len = np.zeros(n) if prodrome_len is None else np.asarray(prodrome_len, float)
    rise = np.zeros(n) if rise is None else np.asarray(rise, float)
    weight = np.ones(n) if weight is None else np.asarray(weight, float)
    end_day = np.where(event, event_day - 1, gen.FOLLOW_UP_END)
    d_pat = np.concatenate([np.full(len(s), i, np.int64) for i, s in enumerate(series)]) if n else np.zeros(0, np.int64)
    d_day = np.concatenate([np.array([d for d, _ in s], np.int64) for s in series])
    d_log = np.concatenate([np.array([v for _, v in s], float) for s in series])
    g = gen.prodrome_offset(d_pat, d_day, event_day, prodrome_len, rise)
    cr = np.exp(d_log)
    if troughs is None:
        troughs = [[] for _ in range(n)]
    t_pat = np.concatenate([np.full(len(s), i, np.int64) for i, s in enumerate(troughs)])
    t_day = np.concatenate([np.array([d for d, _, _ in s], np.int64) for s in troughs])
    t_tr = np.concatenate([np.array([v for _, v, _ in s], float) for s in troughs])
    t_tg = np.concatenate([np.array([v for _, _, v in s], float) for s in troughs])
    return gen.Cohort(
        pid=np.arange(n, dtype=np.int64), age=np.full(n, float(age)), female=np.full(n, bool(female)),
        log_base=np.zeros(n), drift=np.zeros(n), ipv=np.full(n, 0.15), rr=np.ones(n),
        event=event, event_day=event_day, prodrome_len=prodrome_len, rise=rise, weight=weight,
        end_day=end_day.astype(np.int64), d_pat=d_pat, d_day=d_day, d_cr=cr, d_logcr=d_log,
        d_mu=d_log.copy(), d_g=g, d_retest=np.zeros(len(d_pat), bool),
        d_egfr=gen.ckd_epi_2021(cr, np.full(len(d_pat), float(age)), np.full(len(d_pat), bool(female))),
        t_pat=t_pat, t_day=t_day, t_trough=t_tr, t_target=t_tg,
        x_pat=np.zeros(0, np.int64), x_onset=np.zeros(0, np.int64), x_dur=np.zeros(0, np.int64),
        x_mag=np.zeros(0), meta={"p0": 0.05})


def replace_draws(c: gen.Cohort, d_pat, d_day, d_logcr, **patient_fields) -> gen.Cohort:
    """Copy of cohort c with a new set of draws (and optionally patient-level fields)."""
    order = np.lexsort((d_day, d_pat))
    d_pat, d_day, d_logcr = (np.asarray(a)[order] for a in (d_pat, d_day, d_logcr))
    cr = np.exp(d_logcr)
    kw = dict(pid=c.pid, age=c.age, female=c.female, log_base=c.log_base, drift=c.drift, ipv=c.ipv,
              rr=c.rr, event=c.event, event_day=c.event_day, prodrome_len=c.prodrome_len, rise=c.rise,
              weight=c.weight, end_day=c.end_day, t_pat=c.t_pat, t_day=c.t_day, t_trough=c.t_trough,
              t_target=c.t_target, x_pat=c.x_pat, x_onset=c.x_onset, x_dur=c.x_dur, x_mag=c.x_mag,
              meta=dict(c.meta))
    kw.update(patient_fields)
    g = gen.prodrome_offset(d_pat, d_day, kw["event_day"], kw["prodrome_len"], kw["rise"])
    return gen.Cohort(d_pat=d_pat.astype(np.int64), d_day=d_day.astype(np.int64), d_cr=cr,
                      d_logcr=d_logcr.astype(float), d_mu=d_logcr.astype(float), d_g=g,
                      d_retest=np.zeros(len(d_pat), bool),
                      d_egfr=gen.ckd_epi_2021(cr, kw["age"][d_pat], kw["female"][d_pat]), **kw)
