#!/usr/bin/env python
"""Illustrative figure: synthetic creatinine trajectories and their CUSUM paths.

    python scripts/fig_examples.py [--out results/full/figures]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from restest import config as C            # noqa: E402
from restest import cusum as cs             # noqa: E402
from restest import data as D               # noqa: E402
from restest.report import _save, _style    # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "full" / "figures")
    ap.add_argument("--rep", type=int, default=3)
    args = ap.parse_args()
    cfg = C.scenario_config({"name": "core_K20", "n_sim": 1, "horizons": [30],
                             "overrides": {"cohort": {"n_events": 20}}})
    c = D.dev_cohort(cfg, args.rep)
    a = cfg["analysis"]
    sig = cs.sigma_hat(c)
    h = cs.calibrate_h(c, sig, float(a["cusum_k"]), float(a["fa_target_per_year"]))
    paths = cs.run(c, sig, float(a["cusum_k"]), h)
    n_draw = c.pat_stop - c.pat_start
    # an event patient with a clear prodrome observed at >= 2 draws, mid-year
    g_pos = np.bincount(c.d_pat, weights=(c.d_g > 0).astype(float), minlength=c.n)
    ev = np.flatnonzero(c.event & (c.event_day > 110) & (c.event_day < 260) & (g_pos >= 2) & (c.rise > 0.25))
    # a non-event patient with a sizeable excursion, and one quiet non-event patient
    xmax = np.zeros(c.n)
    np.maximum.at(xmax, c.x_pat, c.x_mag)
    ne_x = np.flatnonzero(~c.event & (xmax > 0.25) & (n_draw >= 15))
    ne_q = np.flatnonzero(~c.event & (xmax == 0) & (n_draw >= 15))
    pick = [int(ev[0]), int(ne_x[0]), int(ne_q[0])]
    labels = ["Rejection (prodrome before diagnosis)", "No rejection, transient excursion", "No rejection, stable"]
    colors = ["#d62728", "#ff7f00", "#1f77b4"]
    plt = _style()
    fig, axes = plt.subplots(2, 3, figsize=(6.9, 3.6), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
    for j, (p, lab, col) in enumerate(zip(pick, labels, colors)):
        sl = slice(c.pat_start[p], c.pat_stop[p])
        day, cr, mu = c.d_day[sl], c.d_cr[sl], np.exp(c.d_mu[sl])
        ax = axes[0, j]
        ax.plot(day, mu, color="0.6", lw=0.9, label="true mean")
        ax.plot(day, cr, "o", color=col, ms=3, label="observed")
        base = np.exp(cs.baseline_mean(c, 3)[p])
        ax.axhline(base, color="k", lw=0.6, ls=":")
        if c.event[p]:
            e, L = c.event_day[p], c.prodrome_len[p]
            ax.axvspan(e - L, e, color=col, alpha=0.12, lw=0)
            ax.axvline(e, color=col, ls="--", lw=0.9)
            ax.text(e, ax.get_ylim()[1], " diagnosis", color=col, fontsize=6.5, va="top")
        for q in np.flatnonzero(c.x_pat == p):
            ax.axvspan(c.x_onset[q], c.x_onset[q] + c.x_dur[q], color="#ff7f00", alpha=0.12, lw=0)
        ax.set_title(lab, fontsize=7.5)
        # reset recursion (as used for alarms): S restarts at 0 after every alarm
        z = np.nan_to_num(paths.z[sl], nan=0.0)
        s, cur = np.zeros(len(z)), 0.0
        for i in range(len(z)):
            if i >= int(a["baseline_draws"]):
                cur = max(0.0, cur + z[i] - float(a["cusum_k"]))
            s[i] = cur
            if cur > h:
                cur = 0.0
        al = paths.alarm[sl]
        ax2 = axes[1, j]
        ax2.step(day, s, where="post", color=col)
        ax2.axhline(h, color="k", lw=0.7, ls="--")
        ax2.plot(day[al], s[al], "v", color="k", ms=4)
        ax2.set_xlabel("Days after transplantation")
    axes[0, 0].set_ylabel("Creatinine (mg/dL)")
    axes[1, 0].set_ylabel("CUSUM statistic $S$")
    axes[1, 2].text(axes[1, 2].get_xlim()[1], h, f"h = {h:.1f}", ha="right", va="bottom", fontsize=6.5)
    fig.tight_layout()
    _save(fig, args.out, "fig0_examples")
    print("patients", pick, "sigma_hat", round(sig, 4), "h", round(h, 2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
