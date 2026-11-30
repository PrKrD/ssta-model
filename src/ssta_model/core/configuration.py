"""Small explicit TOML configuration for the historical surface-flux experiment."""

import re
import tomllib
from pathlib import Path

import numpy as np

from ssta_model.paths import resolve_path


def load_configuration(path, root=Path(".")):
    """Resolve repository-relative paths and scalar damping, preserving overrides."""
    root = Path(root).resolve()
    path = Path(path).resolve()
    with path.open("rb") as stream:
        config = tomllib.load(stream)
    for key in ("start_month", "end_month"):
        value = config["experiment"][key]
        if not isinstance(value, str) or not re.fullmatch(
            r"\d{4}-(0[1-9]|1[0-2])", value
        ):
            raise ValueError(f"{key} must be YYYY-MM")
    if config["experiment"]["start_month"] > config["experiment"]["end_month"]:
        raise ValueError("Start month follows end month")
    for key in ("surface_forcing", "surface_damping"):
        if type(config["physics"][key]) is not bool:
            raise ValueError(f"{key} must be boolean")
    diffusion = config["physics"].setdefault("horizontal_diffusion", False)
    if type(diffusion) is not bool:
        raise ValueError("horizontal_diffusion must be boolean")
    kappa = config["parameters"].get("kappa_m2_s", 0.0)
    if type(kappa) not in (float, int) or not np.isfinite(kappa) or kappa < 0:
        raise ValueError("kappa_m2_s must be finite and nonnegative")
    if diffusion and "kappa_m2_s" not in config["parameters"]:
        raise ValueError("Diffusion requires explicit kappa_m2_s")
    solver = config.setdefault("solver", {})
    if diffusion:
        defaults = {
            "rtol": 1e-12,
            "maxiter": 500,
            "relative_limit": 1e-10,
            "budget_limit": 1e-6,
        }
        if set(solver) - set(defaults):
            raise ValueError("Unknown diffusion solver setting")
        for key, default in defaults.items():
            value = solver.setdefault(key, default)
            if type(value) not in (int, float) or not np.isfinite(value) or value <= 0:
                raise ValueError(f"Invalid solver {key}")
        if type(solver["maxiter"]) is not int:
            raise ValueError("maxiter must be integer")
    for key in ("rho_kg_m3", "cp_j_kg_k"):
        value = config["parameters"][key]
        if type(value) not in (int, float) or not np.isfinite(value) or value <= 0:
            raise ValueError(f"{key} must be finite and positive")
    initial = config["initial_conditions"]["temperature_anomaly_k"]
    if type(initial) not in (int, float) or not np.isfinite(initial):
        raise ValueError("Initial anomaly must be finite")
    initial_config = config["initial_conditions"]
    if initial_config.get("kind", "scalar") == "era5":
        if initial_config["month"] != config["experiment"]["start_month"]:
            raise ValueError("ERA5 initial month must equal experiment start month")
        initial_config["directory"] = str(
            resolve_path(root, initial_config.get("directory", "data/processed"))
        )
    elif initial_config.get("kind", "scalar") != "scalar":
        raise ValueError("Unknown initial-condition kind")
    damping = config.setdefault("surface_damping", {})
    damping_path = root / damping.get("configuration", "configs/surface_damping.toml")
    with damping_path.open("rb") as stream:
        baseline = tomllib.load(stream)["surface_damping"]
    if baseline["mode"] != "constant":
        raise ValueError("Only constant damping is supported")
    gamma = damping.get("gamma_w_m2_k", baseline["gamma_w_m2_k"])
    if type(gamma) not in (int, float) or not np.isfinite(gamma) or gamma < 0:
        raise ValueError("Damping must be a finite nonnegative scalar")
    damping["gamma_w_m2_k"] = float(gamma)
    damping["configuration"] = str(damping_path.resolve())
    config.setdefault("inputs", {})["directory"] = str(
        resolve_path(root, config.get("inputs", {}).get("directory", "data/processed"))
    )
    depth = config.setdefault("mixed_layer_depth", {})
    variant = depth.setdefault("variant", "baseline")
    if set(depth) != {"variant"} or variant not in ("baseline", "era5_bilinear"):
        raise ValueError("Unknown mixed-layer-depth variant/settings")
    config["output"]["directory"] = str(
        (root / config["output"]["directory"]).resolve()
    )
    if not Path(config["output"]["directory"]).is_relative_to(
        (root / "runs").resolve()
    ):
        raise ValueError("Generated output must be under runs/")
    if "coupling" in config:
        policy = config["coupling"]
        days = policy.get("max_interval_days")
        if (
            set(policy) != {"max_interval_days"}
            or type(days) not in (int, float)
            or not np.isfinite(days)
            or days <= 0
        ):
            raise ValueError("Coupling interval must be finite positive days")
        if (config["experiment"]["start_month"], config["experiment"]["end_month"]) != (
            "1979-01",
            "1980-12",
        ):
            raise ValueError("Refined coupling is restricted to the two-year pilot")
    if "advection" in config:
        adv = config["advection"]
        if type(adv.get("enabled")) is not bool:
            raise ValueError("advection.enabled must be boolean")
        if adv["enabled"]:
            if set(adv) - {
                "enabled",
                "circulation",
                "baseline_directory",
                "split_order",
                "cfl",
                "held_boundary",
                "engine",
            }:
                raise ValueError("Unknown experimental advection setting")
            if adv.get("engine", "numpy") not in ("numpy", "c"):
                raise ValueError("Advection engine must be numpy or c")
            if (
                config["experiment"]["start_month"],
                config["experiment"]["end_month"],
            ) != ("1979-01", "1980-12"):
                raise ValueError(
                    "Global advection is restricted to the reviewed two-year pilot"
                )
            if adv.get("split_order") not in (
                "surface_then_advection",
                "advection_then_surface",
            ):
                raise ValueError("Unknown advection split order")
            cfl = adv.get("cfl", 0.25)
            if (
                type(cfl) not in (int, float)
                or not np.isfinite(cfl)
                or not 0 < cfl <= 0.25
            ):
                raise ValueError("Advection CFL must be in (0, 0.25]")
            adv["cfl"] = cfl
            if type(adv.get("held_boundary", False)) is not bool:
                raise ValueError("held_boundary must be boolean")
            for name in ("circulation", "baseline_directory"):
                adv[name] = str(resolve_path(root, adv[name]))
    return config
