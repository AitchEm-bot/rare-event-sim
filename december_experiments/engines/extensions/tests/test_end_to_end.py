"""End to end: smoke configuration -> replicate records -> aggregation -> tables and figures;
replicates are deterministic; the CLI entry points run."""
from __future__ import annotations

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from restest import report as R
from restest.runner import run_scenario_serial

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def smoke_run(tmp_path_factory, smoke_cfg):
    out = tmp_path_factory.mktemp("smoke_run")
    paths = run_scenario_serial(smoke_cfg, [1, 2], out, out / "cache", log=lambda *_: None)
    return out, paths


def test_records_complete(smoke_run, smoke_cfg):
    out, paths = smoke_run
    assert len(paths) == 2 and all(p.exists() for p in paths)
    df = pd.concat(pd.read_parquet(p) for p in paths)
    assert set(df.columns) == {"scenario", "rep", "horizon", "method", "strategy", "metric", "value", "true",
                               "true_alt", "ci_lo", "ci_hi"}
    v = smoke_cfg["validation"]
    for m in smoke_cfg["methods"]:
        strategies = set(df[(df.method == m) & (df.horizon == 30)].strategy)
        assert {"true", "apparent", "split", "cv", "cv_fold"} <= strategies, m
        if m in v["repeated_cv_methods"]:
            assert "rcv" in strategies
        if m in v["bootstrap_methods"]:
            assert "boot" in strategies
        if m != "calendar":
            assert {"mon_true", "mon_apparent", "mon_cv", "amoc@0.5"} <= strategies, m
        # secondary horizon: landmark strategies only
        assert set(df[(df.method == m) & (df.horizon == 14)].strategy) <= {"true", "apparent", "split", "cv",
                                                                           "cv_fold"}
    au = df[df.metric == "auroc"]["value"].dropna()
    assert ((au >= 0) & (au <= 1)).all()
    tr = df[(df.strategy == "true") & (df.metric == "auroc")]
    assert tr["value"].notna().all()                    # truth always defined (large test cohort)
    est = df[df.strategy.isin(["apparent", "split", "cv"]) & (df.metric == "auroc")]
    assert est["true"].notna().all()
    meta = df[(df.method == "_meta") & (df.metric == "n_pos_instances")]
    assert (meta["value"] > 0).all()


def test_replicate_is_deterministic(smoke_run, smoke_cfg, tmp_path):
    out, paths = smoke_run
    again = run_scenario_serial(smoke_cfg, [1], tmp_path, out / "cache", log=lambda *_: None)
    a = pd.read_parquet(paths[0])
    b = pd.read_parquet(again[0])
    a, b = (x[x.strategy != "_timing"].reset_index(drop=True) for x in (a, b))
    pd.testing.assert_frame_equal(a, b)


def test_resume_skips_existing(smoke_run, smoke_cfg):
    out, paths = smoke_run
    before = paths[0].stat().st_mtime_ns
    run_scenario_serial(smoke_cfg, [1], out, out / "cache", log=lambda *_: None)
    assert paths[0].stat().st_mtime_ns == before


def test_aggregation_tables_and_figures(smoke_run):
    out, _ = smoke_run
    S = R.summarise_run(out, log=lambda *_: None)
    est = S["estimates"]
    row = est[(est.method == "lr") & (est.strategy == "cv") & (est.metric == "auroc") & (est.horizon == 30)]
    assert len(row) == 1 and row["n"].iloc[0] == 2
    raw = pd.concat(pd.read_parquet(p) for p in sorted((out / "raw" / "smoke").glob("*.parquet")))
    r = raw[(raw.method == "lr") & (raw.strategy == "cv") & (raw.metric == "auroc") & (raw.horizon == 30)]
    assert row["bias"].iloc[0] == pytest.approx(float((r["value"] - r["true"]).mean()))
    assert row["mcse_bias"].iloc[0] == pytest.approx(float((r["value"] - r["true"]).std(ddof=1) / np.sqrt(2)))
    assert not S["truth"].empty and not S["ranking"].empty
    (out / "tables").mkdir(exist_ok=True)
    assert (out / "tables" / "summary_estimates.csv").exists()
    # figures need core_K* names; relabel the smoke scenario as a core scenario for the plotting test
    for k in ("estimates", "truth", "ranking"):
        S[k] = S[k].assign(scenario="core_K5")
    S["meta"] = {}
    made = R.all_figures(S, out / "figures")
    assert not [m for m in made if m.startswith("FAILED")], made
    assert (out / "figures" / "fig1_optimism_vs_events_auroc_h30.pdf").exists()
    assert (out / "figures" / "fig3_amoc_lead_vs_false_alarms.png").exists()
    tabs = R.write_tables(S, out / "tables")
    assert "table2_core_auroc_h30" in tabs and (out / "tables" / "table2_core_auroc_h30.tex").exists()


@pytest.mark.slow
def test_cli_smoke(tmp_path):
    py = sys.executable
    r = subprocess.run([py, str(ROOT / "scripts" / "run_scenario.py"), "--smoke", "--reps", "1", "--out",
                        str(tmp_path)], capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "raw" / "smoke" / "rep_0001.parquet").exists()
    r = subprocess.run([py, str(ROOT / "scripts" / "make_report.py"), "--run", str(tmp_path)],
                       capture_output=True, text=True, timeout=600)
    assert (tmp_path / "tables" / "summary_estimates.csv").exists(), r.stderr
