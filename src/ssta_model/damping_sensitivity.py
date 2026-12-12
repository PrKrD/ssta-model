"""Controlled positive uniform damping sensitivity; original physics unchanged."""

import os
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.core.preview import diffusion_stepper
from ssta_model.expanded_annual_forcing import setup
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.extended_coupling import StageMonitor
from ssta_model.f72_historical_forcing import audit_month
from ssta_model.fixed_layer_baseline import MonthlyRunner
from ssta_model.prescribed_subsurface_experiment import (
    MONTHS,
    SubsurfaceSource,
    provider,
)
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v04j2_damping_sensitivity.toml"
OUT = "runs/scientific_analysis/v04j2_damping_sensitivity"
CASES = {"J2-L": 8.0, "J2-H": 24.0}


def relaxation_rate(depth, gamma):
    """Surface thermal relaxation in s^-1 for H in metres."""
    depth = np.asarray(depth, dtype=float)
    if np.any(depth <= 0) or gamma <= 0:
        raise ValueError("Positive depth and damping required")
    return gamma / (1025.0 * 3990.0 * depth)


class DampingRunner(MonthlyRunner):
    """Reconstruct only the experiment-local accepted implicit operator."""

    def __init__(self, *args, gamma, **kwargs):
        super().__init__(*args, **kwargs)
        item = self.item
        rate = (
            None
            if self.control
            else np.where(
                item["exchange"]["supported"], item["exchange"]["lambda"], 0.0
            )
        )
        self.s = diffusion_stepper(item["geometry"], item["data"], gamma, 1000.0, rate)
        self.s.rtol = 1e-14
        self.s.diagnostics = self.sink
        self.s.method = "crank_nicolson"
        self.monitor = StageMonitor(item, self.s)
        assert self.s.gamma == gamma


def production(root):
    assert all(
        os.environ.get(k) == "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    )
    out = root / OUT
    assert read(out / "preflight.json")["passed"]
    snapshot(
        root,
        out / "execution_sources/production",
        list(code_records(root)) + [CONFIG, "experiments/run_v04j2_damping.py"],
    )
    save(
        out / "production_started.json",
        {"cases": CASES, "four_new_trajectories_only": True},
    )
    started = perf_counter()
    context, items = setup(root)
    checks = {}
    for case, gamma in CASES.items():
        (out / case).mkdir()
        runners, states = {}, {}
        providers = {h: provider(root, h) for h in items}
        for h, item in items.items():
            zero = np.where(item["data"]["active"], 0.0, np.nan)
            save(
                out / case / f"initial_{h}.json",
                {"time": "2008-02-01", "active_values_exact_zero": True},
            )
            from ssta_model.argo_observations import write_dataset

            write_dataset(
                xr.Dataset(
                    {"temperature_anomaly": (("latitude", "longitude"), zero)},
                    coords={
                        "latitude": item["data"]["latitude"],
                        "longitude": item["data"]["longitude"],
                    },
                    attrs={"time": "2008-02-01T00:00:00", "units": "K"},
                ),
                out / case / f"initial_{h}.nc",
            )
            for phase in ["control", "model"]:
                runners[phase, h] = DampingRunner(
                    root,
                    context,
                    item,
                    h,
                    gamma=gamma,
                    control=phase == "control",
                    days=0.5,
                    configuration_path=CONFIG,
                    forcing_provider=providers[h],
                    months=MONTHS,
                    prescribed_source_provider=None
                    if phase == "control"
                    else SubsurfaceSource(root, h, item, False),
                )
                states[phase, h] = zero.copy()
        for i in range(1, 61):
            for h, item in items.items():
                previous = states["control", h]
                audits = {}
                for phase in ["control", "model"]:
                    old = states[phase, h]
                    folder = out / case / phase / h / str(MONTHS[i])
                    new = runners[phase, h].month(
                        i,
                        old,
                        None if phase == "control" else previous,
                        None if phase == "control" else states["control", h],
                        folder,
                        completed_states=i in [1, 13],
                    )
                    states[phase, h] = new
                    audits[phase] = audit_month(
                        root,
                        folder,
                        old,
                        new,
                        item,
                        providers[h],
                        i,
                        phase == "control",
                    )
                    if i in [1, 13]:
                        ref = (
                            out
                            / "numerical_verification"
                            / case
                            / phase
                            / h
                            / str(MONTHS[i])
                        )
                        quarter = DampingRunner(
                            root,
                            context,
                            item,
                            h,
                            gamma=gamma,
                            control=phase == "control",
                            days=0.25,
                            configuration_path=CONFIG,
                            forcing_provider=providers[h],
                            months=MONTHS,
                            prescribed_source_provider=None
                            if phase == "control"
                            else SubsurfaceSource(root, h, item, False),
                        )
                        quarter.month(
                            i,
                            old,
                            None if phase == "control" else previous,
                            None if phase == "control" else states["control", h],
                            ref,
                            completed_states=True,
                        )
                        key = f"{case}_{phase}_{h}_{i}"
                        result = comparison(
                            root, item, h, folder, ref, key, destination=OUT
                        )
                        save(out / f"bounded_check_{key}.json", result)
                        checks[key] = result
                        if not result["all_passed"]:
                            save(
                                out / "acceptance_blocker.json",
                                {
                                    "check": key,
                                    "result": result,
                                    "unchanged_tolerances": True,
                                },
                            )
                            raise RuntimeError(
                                "Original numerical acceptance failure: " + key
                            )
                save(out / case / f"monthly_audit_{h}_{i}.json", audits)
                print(case, h, i, str(MONTHS[i]), flush=True)
    save(
        out / "numerical_acceptance.json",
        {
            "all_passed": len(checks) == 16
            and all(v["all_passed"] for v in checks.values()),
            "checks": checks,
        },
    )
    save(
        out / "production_runtime.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "full_cases": CASES,
            "fresh_controls": 2,
            "intervals": 60,
            "endpoints": 61,
        },
    )


def diagnostics(root):
    """Local transfer diagnostics, not the coupled solution or fitted parameters."""
    from scipy.signal import periodogram

    from ssta_model.analysis.modern_circulation import quantiles as weighted_quantile
    from ssta_model.argo_observations import write_dataset
    from ssta_model.expanded_annual_forcing import config as annual_config
    from ssta_model.surface_feedback_diagnosis import groups

    out = root / OUT
    _, items = setup(root)
    results = {}
    for h, item in items.items():
        d = item["data"]
        active = d["active"]
        area = d["area"][active]
        depth = d["H"][active]
        masks = {
            k: v.reshape(active.shape)[active]
            for k, v in groups(d["latitude"], d["longitude"], d["H"].ravel()).items()
        }
        masks["all"] = np.ones(len(depth), bool)
        cfg = annual_config(root)
        with xr.open_dataset(root / cfg["inputs"][h + "_basis"]) as b:
            pcs = b.standardized_pc.values
        with xr.open_dataset(
            root
            / f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc"
        ) as b:
            beta = b.turbulent.values[:, active] + b.ekman.values[:, active]
        ob = np.where(item["exchange"]["supported"], item["exchange"]["lambda"], 0)[
            active
        ]
        maps = {}
        for gamma in [8.0, 16.072239642825945, 24.0]:
            rate = relaxation_rate(depth, gamma)
            row = {}
            for label, rate_used in [
                ("surface", rate),
                ("surface_plus_obduction", rate + ob),
            ]:
                variance = np.zeros(len(depth))
                input_var = np.zeros(len(depth))
                for start in range(0, len(depth), 2000):
                    end = min(start + 2000, len(depth))
                    tendency = (
                        pcs @ beta[:, start:end] / (1025 * 3990 * depth[start:end])
                    )
                    freq, psd = periodogram(
                        tendency,
                        fs=12 / (365.2425 * 86400),
                        axis=0,
                        detrend="constant",
                        scaling="density",
                    )
                    gain = 1 / (
                        rate_used[None, start:end] ** 2
                        + (2 * np.pi * freq[:, None]) ** 2
                    )
                    variance[start:end] = np.sum(psd * gain, axis=0) * (
                        freq[1] - freq[0]
                    )
                    input_var[start:end] = tendency.var(0)
                row[label] = {}
                for group, mask in masks.items():
                    if not mask.any():
                        continue
                    row[label][group] = {
                        "tau_days_quantiles": weighted_quantile(
                            1 / rate_used[mask] / 86400, area[mask], [0.05, 0.5, 0.95]
                        ),
                        "tau_days_area_mean": float(
                            np.average(1 / rate_used[mask] / 86400, weights=area[mask])
                        ),
                        "stationary_periodogram_response_variance_K2": float(
                            np.average(variance[mask], weights=area[mask])
                        ),
                        "fixed_forcing_tendency_variance_K2_s2": float(
                            np.average(input_var[mask], weights=area[mask])
                        ),
                    }
                maps[f"tau_{label}_{gamma}"] = (("cell",), 1 / rate_used / 86400)
                maps[f"spectral_response_variance_{label}_{gamma}"] = (
                    ("cell",),
                    variance,
                )
                row[label]["unit_initial_response_days"] = [0, 30, 90, 365, 1826]
                row[label]["area_mean_unit_initial_decay"] = [
                    float(np.average(np.exp(-rate_used * day * 86400), weights=area))
                    for day in [0, 30, 90, 365, 1826]
                ]
            results[f"{h}/{gamma}"] = row
        write_dataset(
            xr.Dataset(
                maps,
                coords={"cell": np.flatnonzero(active)},
                attrs={
                    "spectral_time_convention": "Monthly index FFT, 365.2425-day mean year; not exact irregular-calendar transform",
                    "record": "574 monthly annual24 coefficients applied to original standardized PCs1979-01through2026-10",
                    "meaning": "Local stationary slab transfer only; no spatial transport or boundary effects, no coupled forecast",
                },
            ),
            out / f"analytical_{h}.nc",
        )
    save(
        out / "analytical_diagnostics.json",
        {
            "complete": True,
            "results": results,
            "record_length_limitation": "47.8 years finite monthly record cannot robustly establish interdecadal skill; monthly-index spectral approximation, no extra intermediate states",
            "SST_feedback_not_fixed_layer_feedback": True,
        },
    )
