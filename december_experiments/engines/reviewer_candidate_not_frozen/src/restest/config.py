"""Configuration: configs/base.yaml + per-scenario overrides -> one dict per scenario.

Overrides are merged strictly: a key that does not exist in base.yaml raises, so a
typo in grid.yaml cannot silently fall back to a default.
"""
from __future__ import annotations

import copy
import hashlib
import json
import zlib
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = ROOT / "configs"


def load_yaml(path) -> dict:
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


def deep_merge(base: dict, overlay: dict | None, path: str = "") -> dict:
    """Recursive merge; overlay wins. Unknown keys raise KeyError."""
    out = copy.deepcopy(base)
    for key, value in (overlay or {}).items():
        where = f"{path}.{key}" if path else key
        if key not in out:
            raise KeyError(f"override key '{where}' does not exist in base config")
        if isinstance(value, dict) and isinstance(out[key], dict):
            out[key] = deep_merge(out[key], value, where)
        else:
            out[key] = copy.deepcopy(value)
    return out


def load_base(path=None) -> dict:
    return load_yaml(path or CONFIG_DIR / "base.yaml")


def load_grid(path=None) -> list[dict]:
    """Scenario specs from grid.yaml with defaults filled in."""
    spec = load_yaml(path or CONFIG_DIR / "grid.yaml")
    defaults = spec.get("defaults", {})
    out, seen = [], set()
    for sc in spec["scenarios"]:
        if sc["name"] in seen:
            raise ValueError(f"duplicate scenario name {sc['name']}")
        seen.add(sc["name"])
        out.append({
            "name": sc["name"],
            "block": sc.get("block", "other"),
            "n_sim": int(sc.get("n_sim", defaults.get("n_sim", 250))),
            "horizons": list(sc.get("horizons", defaults.get("horizons", [30]))),
            "overrides": sc.get("overrides", {}),
        })
    return out


def scenario_config(scenario: dict, base: dict | None = None) -> dict:
    """Merged configuration for one scenario."""
    # Add the optional fixed-grid cap only for scenarios that request it.
    # Preserve the old merged configuration exactly for all existing scenarios.
    base_cfg = base if base is not None else load_base()
    overrides = scenario.get("overrides", {})
    if "landmark_end" in overrides.get("analysis", {}) and "landmark_end" not in base_cfg["analysis"]:
        base_cfg = copy.deepcopy(base_cfg)
        base_cfg["analysis"]["landmark_end"] = 365
    cfg = deep_merge(base_cfg, overrides)
    horizons = sorted(int(h) for h in scenario.get("horizons", cfg["analysis"]["horizons"]))
    if cfg["analysis"]["primary_horizon"] not in horizons:
        raise ValueError(f"{scenario['name']}: primary horizon missing from horizons {horizons}")
    cfg["analysis"]["horizons"] = horizons
    cfg["scenario"] = {"name": scenario["name"], "block": scenario.get("block", "other"),
                       "n_sim": int(scenario.get("n_sim", cfg["run"]["n_sim"])),
                       "horizons": horizons}
    return cfg


def smoke_config(path=None) -> dict:
    spec = load_yaml(path or CONFIG_DIR / "smoke.yaml")
    base = deep_merge(load_base(), spec.get("overrides", {}))
    scen = dict(spec["scenario"])
    scen.setdefault("overrides", {})
    return scenario_config(scen, base)


def stable_key(name: str) -> int:
    """Deterministic 31-bit integer for a string (Python's hash() is salted)."""
    return zlib.crc32(name.encode("utf-8")) & 0x7FFFFFFF


def config_digest(cfg: dict) -> str:
    blob = json.dumps(cfg, sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha1(blob).hexdigest()[:12]
