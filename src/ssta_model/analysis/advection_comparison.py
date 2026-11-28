"""Small, isolated 1979–1980 regional pilots; the production runner is unchanged."""

import argparse
import hashlib
import json
import platform
import resource
import subprocess
import sys
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.advection_benchmarks import DAY, run_benchmarks
from ssta_model.analysis.mean_stress_verification import fingerprint
from ssta_model.core.configuration import load_configuration
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.physics.advection import face_boundary, spherical_transport
from ssta_model.physics.horizontal_diffusion import build_diffusion

CASES = {
    "A0": {"method": "control"},
    "A1": {"method": "explicit"},
    "B1": {"method": "implicit"},
    "B2": {"method": "implicit", "max_step": DAY},
    "C1": {"method": "muscl"},
    "C_reverse": {"method": "muscl", "reverse": True},
    "C_weekly_split": {"method": "muscl", "outer_step": 7 * DAY},
    "A0_weekly_split": {"method": "control", "outer_step": 7 * DAY},
    "C_held_boundary": {"method": "muscl", "held_boundary": True},
    "C_refined_advection": {"method": "muscl", "cfl": 0.1},
    "B_halfday": {"method": "implicit", "max_step": 0.5 * DAY},
    "A_refined_time": {"method": "explicit", "cfl": 0.05},
}


def select_patch(d, halo=2):
    available = (
        (d.model_active.values == 1)
        & np.isfinite(d.H.values)
        & np.isfinite(d.u_geo.values + d.u_Ek.values)
        & np.isfinite(d.v_geo.values + d.v_Ek.values)
    )
    choices = []
    for north in np.arange(-54.5, -45.49, 0.25):
        for west in np.arange(160, 180.01, 0.25):
            y = int(round((90 - north) * 4))
            x = int(round(west * 4))
            valid = available[y - halo : y + 21 + halo, x - halo : x + 81 + halo]
            if valid.shape == (21 + 2 * halo, 81 + 2 * halo) and valid.all():
                score = (north + 50) ** 2 + (
                    np.cos(np.deg2rad(-52.5)) * (west - 170)
                ) ** 2
                choices.append((float(score), float(north), float(west), y, x))
    if not choices:
        raise ValueError("No comparable fully supported patch in search window")
    best = min(choices)
    y, x = best[3:]
    return (
        slice(y - halo, y + 21 + halo),
        slice(x - halo, x + 81 + halo),
        {
            "north": best[1],
            "south": best[1] - 5,
            "west": best[2],
            "east": best[2] + 20,
            "interior_cells": 1701,
            "halo_cells": halo,
            "candidate_count": len(choices),
            "criterion": "minimum squared latitude/longitude centre displacement, longitude scaled by cos(-52.5°), then north/west lexical tie break",
            "requested_patch_unsupported_halo_cells": int(
                (~available[558:583, 678:763]).sum()
            ),
        },
    )


def prepare_inputs(output, pilot):
    with Path(pilot).open("rb") as f:
        pilot_config = tomllib.load(f)
    if (
        pilot_config["experiment"]["start_month"],
        pilot_config["experiment"]["end_month"],
    ) != ("1979-01", "1980-12"):
        raise ValueError("This pilot is restricted to January 1979–December 1980")
    e = pilot_config["experiment"]
    if (
        e["requested_north"],
        e["requested_south"],
        e["requested_west"],
        e["requested_east"],
        e["halo_cells"],
        e["assessment_buffer_cells"],
    ) != (-50.0, -55.0, 170.0, 190.0, 2, 3):
        raise ValueError(
            "Pilot geometry contract changed; define a separate reviewed experiment"
        )
    config = load_configuration(pilot_config["inputs"]["baseline_config"])
    product = Path(pilot_config["inputs"]["circulation"])
    processed = Path(config["inputs"]["directory"])
    primary = Path(config["output"]["directory"]) / "south_sst.nc"
    protected = [
        Path(pilot),
        product,
        product.with_suffix(".manifest.json"),
        primary,
        Path(pilot_config["inputs"]["baseline_config"]),
        Path(config["surface_damping"]["configuration"]),
        *[
            processed / f"south_{k}.nc"
            for k in ["pcs", "regression", "surface_h_era5_bilinear", "era5_ssta"]
        ],
        processed / "era5_ocean_mask.nc",
    ]
    primary_config_path = primary.parent / "configuration.json"
    baseline_definition = json.loads(primary_config_path.read_text())
    for key in ["parameters", "physics", "mixed_layer_depth"]:
        if baseline_definition[key] != config[key]:
            raise ValueError("Boundary baseline physical configuration differs")
    assert (
        baseline_definition["surface_damping"]["gamma_w_m2_k"]
        == config["surface_damping"]["gamma_w_m2_k"]
    )
    protected.append(primary_config_path)
    hashes = {str(p): fingerprint(p) for p in protected}
    stored_manifest = json.loads(product.with_suffix(".manifest.json").read_text())
    assert fingerprint(product) == stored_manifest["output_fingerprint"]

    with xr.open_dataset(product) as original:
        needed = original[
            ["H", "model_cell_area", "model_active", "u_geo", "v_geo", "u_Ek", "v_Ek"]
        ].load()
    ys, xs, selection = select_patch(needed)
    patch = needed.isel(latitude=ys, longitude=xs)
    h = 2
    ny, nx = 21, 81
    lat, lon = patch.latitude.values[h:-h], patch.longitude.values[h:-h]
    with xr.open_dataset(processed / "south_regression.nc") as d:
        assert d.coefficient.attrs["units"] == "W m-2 per EOF-training PC SD"
        assert np.array_equal(d.mode, np.arange(1, 13))
        beta = d.coefficient.sel(latitude=lat, longitude=lon).values
        assert np.isfinite(beta).all() and beta.shape == (12, ny, nx)
    months = np.arange(np.datetime64("1979-01"), np.datetime64("1981-01"))
    with xr.open_dataset(processed / "south_pcs.nc") as d:
        positions = np.searchsorted(d.time.values.astype("datetime64[M]"), months)
        assert np.array_equal(d.time.values.astype("datetime64[M]")[positions], months)
        pcs = d.standardized_pc.values[positions]
    forcing = np.stack([reconstruct_month(pc, beta) for pc in pcs[1:]])
    with xr.open_dataset(primary) as d:
        sub = d.sel(latitude=patch.latitude, longitude=patch.longitude)
        assert np.array_equal(sub.H.values, patch.H.values, equal_nan=True)
        assert (sub.input_valid.values == 1).all()
        assert np.array_equal(sub.forcing_month.values[:23], months[1:].astype(str))
        baseline = np.concatenate(
            [
                sub.initial_sst_anomaly.values[None],
                sub.sst_anomaly.isel(time=slice(0, 23)).values.astype(float),
            ]
        )
        ends = d.time.values[:23].astype("datetime64[s]")
    times = np.r_[np.datetime64("1979-02-01", "s"), ends]
    expected = (months + 1).astype("datetime64[s]")
    assert np.array_equal(times, expected) and np.isfinite(baseline).all()
    with xr.open_dataset(processed / "south_era5_ssta.nc") as d:
        obs = (
            d.sst_anomaly.sel(latitude=lat, longitude=lon)
            .isel(time=slice(0, 24))
            .values.astype(float)
        )
        assert np.array_equal(d.time.values[:24].astype("datetime64[M]"), months)
        assert np.array_equal(baseline[0, h:-h, h:-h], obs[0], equal_nan=True)
    assert np.isfinite(obs).all()
    area = patch.model_cell_area.values[h:-h, h:-h]
    source = {
        "latitude": lat,
        "longitude": lon,
        "H_halo": patch.H.values,
        "u_halo": patch.u_geo.values + patch.u_Ek.values,
        "v_halo": patch.v_geo.values + patch.v_Ek.values,
        "area": area,
        "baseline_halo": baseline,
        "forcing": forcing,
        "observed": obs,
        "time_seconds": times.astype(np.int64),
        "month": months.astype(str),
    }
    np.savez_compressed(output / "inputs.npz", **source)
    grid = spherical_transport(
        lat, lon, area, source["H_halo"], source["u_halo"], source["v_halo"]
    )
    np.savez_compressed(
        output / "shared_geometry.npz",
        volume=grid.volume,
        east_transport=grid.east,
        south_transport=grid.south,
        divergence=grid.divergence,
    )
    constant_checks = {}

    def constant_boundary(t):
        return (np.ones(ny), np.ones(ny), np.ones(nx), np.ones(nx))

    for name, method, max_step in [
        ("A1", "explicit", None),
        ("B1", "implicit", None),
        ("B2", "implicit", DAY),
        ("C1", "muscl", None),
    ]:
        new, budget = grid.advance(
            np.ones((ny, nx)),
            31 * DAY,
            constant_boundary,
            method,
            cfl=0.25 if method == "muscl" else 0.8,
            max_step=max_step,
        )
        constant_checks[name] = {
            "maximum_constant_tracer_residual_K": float(np.max(abs(new - 1))),
            **budget,
        }
    (output / "real_geometry_constant_checks.json").write_text(
        json.dumps(constant_checks, indent=2)
    )
    metadata = {
        "selection": selection,
        "base_revision": subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        ).stdout.strip(),
        "software": {"python": platform.python_version(), "numpy": np.__version__},
        "implementation_fingerprints": {
            str(p): fingerprint(p)
            for p in [
                Path(__file__),
                Path("src/ssta_model/physics/advection.py"),
                Path("src/ssta_model/analysis/advection_benchmarks.py"),
                Path("src/ssta_model/core/diffusion.py"),
                Path("src/ssta_model/physics/horizontal_diffusion.py"),
            ]
        },
        "pilot_config": pilot_config,
        "baseline_config": config,
        "input_fingerprints": hashes,
        "boundary_source": str(primary),
        "boundary_precision": "existing float32 monthly baseline SST, float64 initial state; no observational inflow",
        "initial_state_time": str(times[0]),
        "last_state_time": str(times[-1]),
        "physical_parameters": {
            **config["parameters"],
            "gamma": config["surface_damping"]["gamma_w_m2_k"],
        },
        "halo_shape": list(patch.H.shape),
        "assessment_cells": int((ny - 6) * (nx - 6)),
    }
    (output / "metadata.json").write_text(json.dumps(metadata, indent=2))
    return metadata


def regional_steps(inputs, parameters, options):
    setup_start = perf_counter()
    h = 2
    depth = inputs["H_halo"][h:-h, h:-h]
    area = inputs["area"]
    ny, nx = depth.shape
    lat, lon = inputs["latitude"], inputs["longitude"]
    grid = spherical_transport(
        lat, lon, area, inputs["H_halo"], inputs["u_halo"], inputs["v_halo"]
    )
    # Keep the complete cyclic longitude axis for the existing diffusion builder,
    # with ONLY regional cells active. This avoids a spurious regional wrap face.
    all_lon = np.arange(0, 360, 0.25)
    cols = np.rint(lon * 4).astype(int)
    valid = np.zeros((ny, len(all_lon)), dtype=bool)
    valid[:, cols] = True
    full_h = np.full(valid.shape, np.nan)
    full_h[:, cols] = depth
    full_area = np.full(valid.shape, np.nan)
    full_area[:, cols] = area
    geom = build_diffusion(
        lat, all_lon, full_area, full_h, valid, parameters["kappa_m2_s"]
    )
    diffuser = DiffusionStepper(
        geom,
        full_h,
        full_area,
        parameters["rho_kg_m3"],
        parameters["cp_j_kg_k"],
        parameters["gamma"],
    )
    frames = [inputs["baseline_halo"][0, h:-h, h:-h].copy()]
    rows = []
    t = frames[0].copy()
    state_times = inputs["time_seconds"]
    geometry_setup_seconds = perf_counter() - setup_start
    wall = perf_counter()
    for month in range(23):
        duration = float(state_times[month + 1] - state_times[month])
        initial = t.copy()
        full_f = np.full(valid.shape, np.nan)
        full_f[:, cols] = inputs["forcing"][month]

        def boundary(seconds):
            fraction = 0 if options.get("held_boundary") else seconds / duration
            if not -1e-12 <= fraction <= 1 + 1e-12:
                raise ValueError("Boundary extrapolation forbidden")
            halo = (1 - fraction) * inputs["baseline_halo"][month] + fraction * inputs[
                "baseline_halo"
            ][month + 1]
            return face_boundary(halo, ny, nx)

        pieces = max(1, int(np.ceil(duration / options.get("outer_step", duration))))
        outer_dt = duration / pieces
        logs = []
        diffusion_source = 0.0
        diff_residual = 0.0
        diff_iters = 0

        def diffusion_step(state):
            nonlocal diffusion_source, diff_residual, diff_iters
            full = np.full(valid.shape, np.nan)
            full[:, cols] = state
            new, info = diffuser.step(full, full_f, outer_dt)
            result = new[:, cols]
            diffusion_source += outer_dt * float(
                np.sum(
                    area
                    * (inputs["forcing"][month] - parameters["gamma"] * result)
                    / (parameters["rho_kg_m3"] * parameters["cp_j_kg_k"])
                )
            )
            diff_residual = max(diff_residual, info["maximum_budget_residual_w_m2"])
            diff_iters += info["solver_iterations"]
            return result

        def advection_step(state, k):
            if options["method"] == "control":
                return state
            cfl = options.get("cfl", 0.25 if options["method"] == "muscl" else 0.8)
            result, log = grid.advance(
                state,
                outer_dt,
                boundary,
                options["method"],
                offset=k * outer_dt,
                cfl=cfl,
                max_step=options.get("max_step"),
            )
            logs.append(log)
            return result

        for k in range(pieces):
            if options.get("reverse"):
                t = advection_step(t, k)
                t = diffusion_step(t)
            else:
                t = diffusion_step(t)
                t = advection_step(t, k)
        frames.append(t.copy())
        external = sum(x["external_outward_K_m3"] for x in logs)
        correction = sum(x["divergence_correction_K_m3"] for x in logs)
        change = float(np.sum(grid.volume * (t - initial)))
        scale = max(
            abs(diffusion_source),
            abs(external),
            abs(correction),
            float(np.sum(grid.volume * abs(t - initial))),
            1.0,
        )
        rows.append(
            {
                "month": str(inputs["month"][month + 1]),
                "dt_seconds": duration,
                "advection_substeps": sum(x["substeps"] for x in logs),
                "max_inward_CFL": max((x["max_inward_CFL"] for x in logs), default=0.0),
                "max_absolute_face_CFL": max(
                    (x["max_absolute_face_CFL"] for x in logs), default=0.0
                ),
                "advection_relative_budget_residual": max(
                    (x["relative_budget_residual"] for x in logs), default=0.0
                ),
                "external_outward_K_m3": external,
                "divergence_correction_K_m3": correction,
                "whole_step_relative_budget_residual": abs(
                    change - diffusion_source + external - correction
                )
                / scale,
                "diffusion_budget_max_W_m2": diff_residual,
                "diffusion_iterations": diff_iters,
            }
        )
    inflow_flux = float(
        np.maximum(grid.east[:, 0], 0).sum()
        + np.maximum(-grid.east[:, -1], 0).sum()
        + np.maximum(grid.south[0], 0).sum()
        + np.maximum(-grid.south[-1], 0).sum()
    )
    if max(r["advection_relative_budget_residual"] for r in rows) > 1e-10:
        raise RuntimeError("Advection interval budget verification failed")
    if max(r["whole_step_relative_budget_residual"] for r in rows) > 1e-9:
        raise RuntimeError("Coupled regional budget verification failed")
    return np.stack(frames), {
        "seconds": perf_counter() - wall,
        "geometry_setup_seconds": geometry_setup_seconds,
        "implicit_factors": [
            {
                "dt_seconds": dt,
                "system_nnz": int(system.nnz),
                "LU_nnz": int(lu.L.nnz + lu.U.nnz),
            }
            for dt, (system, lu) in grid.factors.items()
        ],
        "monthly": rows,
        "matrix_shape": list(grid.matrix.shape),
        "geometry_sha256": hashlib.sha256(
            grid.volume.tobytes() + grid.east.tobytes() + grid.south.tobytes()
        ).hexdigest(),
        "matrix_nnz": grid.matrix.nnz,
        "implicit_factor_count": len(grid.factors),
        "implicit_setup_seconds": grid.setup_seconds,
        "max_implicit_linear_residual": grid.max_linear_residual,
        "peak_process_rss_bytes": int(
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        )
        * (1 if sys.platform == "darwin" else 1024),
        "nominal_month_inward_CFL31": float(grid.inward_rate.max() * 31 * DAY),
        "boundary_flushing_days": float(grid.volume.sum() / inflow_flux / DAY)
        if inflow_flux > 0
        else None,
    }


def worker(output, case):
    output = Path(output)
    metadata = json.loads((output / "metadata.json").read_text())
    with np.load(output / "inputs.npz", allow_pickle=False) as d:
        inputs = dict(d)
    options = CASES[case].copy()
    numerics = metadata["pilot_config"]["numerics"]
    if options["method"] == "explicit" and case != "A_refined_time":
        options["cfl"] = numerics["explicit_inward_cfl"]
    if options["method"] == "muscl" and case != "C_refined_advection":
        options["cfl"] = numerics["muscl_absolute_face_cfl"]
    if case == "B2":
        options["max_step"] = numerics["implicit_short_step_days"] * DAY
    frames, info = regional_steps(inputs, metadata["physical_parameters"], options)
    path = output / f"{case}.nc"
    if path.exists():
        raise FileExistsError(path)
    xr.Dataset(
        {
            "sst_anomaly": (("month", "latitude", "longitude"), frames, {"units": "K"}),
            "time_bounds": (
                ("month", "bounds"),
                np.c_[
                    np.r_[inputs["time_seconds"][0], inputs["time_seconds"][:-1]],
                    inputs["time_seconds"],
                ]
                .astype("datetime64[s]")
                .astype("datetime64[ns]"),
            ),
            "integrated_interval_seconds": (
                "month",
                np.r_[0, np.diff(inputs["time_seconds"])],
                {"units": "s"},
            ),
            "initial_state": ("month", np.r_[1, np.zeros(23)].astype("i1")),
        },
        coords={
            "month": inputs["month"],
            "latitude": inputs["latitude"],
            "longitude": inputs["longitude"],
            "time": (
                "month",
                inputs["time_seconds"].astype("datetime64[s]").astype("datetime64[ns]"),
            ),
        },
        attrs={
            "experiment": case,
            "advection": str(options),
            "no_exchange": "No subduction or obduction",
            "time_convention": "UTC interval-end states; January is observed initialization at 1979-02-01, not integrated",
            "boundary": "prescribed existing baseline inflow; no-normal regional diffusion for every case",
        },
    ).to_netcdf(
        path, encoding={"sst_anomaly": {"zlib": True, "complevel": 4, "dtype": "f8"}}
    )
    (output / f"{case}.json").write_text(json.dumps(info, indent=2))


def weighted_comparison(a, b, area, mask):
    weights = area[mask]
    weights = weights / weights.sum()
    aa, bb = a[:, mask], b[:, mask]
    delta = aa - bb
    ac = aa - (aa * weights).sum(axis=1)[:, None]
    bc = bb - (bb * weights).sum(axis=1)[:, None]
    covariance = (ac * bc * weights).sum(axis=1)
    denominator = np.sqrt(
        (ac * ac * weights).sum(axis=1) * (bc * bc * weights).sum(axis=1)
    )
    return {
        "RMSE": float(np.sqrt(np.mean(np.sum(delta * delta * weights, axis=1)))),
        "maximum_abs_difference": float(np.max(abs(delta))),
        "mean_monthly_spatial_correlation": float(np.mean(covariance / denominator)),
        "monthly_RMSE": np.sqrt((delta * delta * weights).sum(axis=1)).tolist(),
        "regional_mean": (aa * weights).sum(axis=1).tolist(),
        "reference_regional_mean": (bb * weights).sum(axis=1).tolist(),
        "reference_spatial_variance": (bc * bc * weights).sum(axis=1).tolist(),
        "spatial_variance": (ac * ac * weights).sum(axis=1).tolist(),
    }


def summarize(output):
    with np.load(output / "inputs.npz") as d:
        inputs = dict(d)
    frames = {}
    for case in CASES:
        with xr.open_dataset(output / f"{case}.nc") as d:
            frames[case] = d.sst_anomaly.values
    area = inputs["area"]
    ny, nx = area.shape
    y, x = np.mgrid[:ny, :nx]
    distance = np.minimum.reduce([y, ny - 1 - y, x, nx - 1 - x])
    masks = {
        "all": np.ones(area.shape, dtype=bool),
        "assessment": distance >= 3,
        "boundary": distance < 3,
    }
    result = {}
    for case, frame in frames.items():
        assert frame.shape == (24, ny, nx) and np.array_equal(frame[0], frames["A0"][0])
        result[case] = {
            region: {
                "vs_control": weighted_comparison(
                    frame[1:], frames["A0"][1:], area, mask
                ),
                "vs_ERA5": weighted_comparison(
                    frame[1:], inputs["observed"][1:], area, mask
                ),
            }
            for region, mask in masks.items()
        }
        result[case]["cost"] = json.loads((output / f"{case}.json").read_text())
        result[case]["buffer_RMS_vs_control"] = {
            str(r): weighted_comparison(
                frame[1:], frames["A0"][1:], area, distance == r
            )["RMSE"]
            for r in range(6)
        }
    result["pairwise_assessment"] = {
        f"{a}_vs_{b}": weighted_comparison(
            frames[a][1:], frames[b][1:], area, masks["assessment"]
        )["RMSE"]
        for a, b in [
            ("A1", "B1"),
            ("A1", "B2"),
            ("A1", "C1"),
            ("B1", "B2"),
            ("B2", "C1"),
            ("C1", "C_refined_advection"),
            ("C1", "C_reverse"),
            ("C1", "C_weekly_split"),
            ("A0", "A0_weekly_split"),
            ("C1", "C_held_boundary"),
            ("B2", "B_halfday"),
            ("B1", "A_refined_time"),
            ("B2", "A_refined_time"),
            ("B_halfday", "A_refined_time"),
        ]
    }
    # Matched-control differences expose splitting effects separately from control refinement.
    result["split_effect_on_advection_response"] = weighted_comparison(
        (frames["C1"] - frames["A0"])[1:],
        (frames["C_weekly_split"] - frames["A0_weekly_split"])[1:],
        area,
        masks["assessment"],
    )
    metadata = json.loads((output / "metadata.json").read_text())
    assert len({result[c]["cost"]["geometry_sha256"] for c in CASES}) == 1
    result["inputs_unchanged"] = all(
        fingerprint(Path(p)) == v for p, v in metadata["input_fingerprints"].items()
    )
    assert result["inputs_unchanged"]
    (output / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)
    )
    make_figures(output, inputs, frames, result)
    return result


def make_figures(output, inputs, frames, result):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with np.load(output / "synthetic_profiles.npz") as d:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4), constrained_layout=True)
        for ax, name in zip(axes, ["gaussian", "sharp"], strict=True):
            for case in ["analytic", "A1", "B1", "B2", "C1"]:
                ax.plot(d[f"{name}_{case}"], label=case)
            ax.set(
                title=name, xlabel="Periodic longitude cell", ylabel="Synthetic tracer"
            )
            ax.legend()
        fig.savefig(output / "synthetic_translation.png", dpi=150)
        plt.close(fig)
    synthetic = json.loads((output / "synthetic.json").read_text())
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    ns = np.array([64, 128, 256])
    errors = [synthetic["spatial_convergence"][str(n)]["RMS_error"] for n in ns]
    axes[0].loglog(32 / ns, errors, "o-")
    axes[0].set(
        xlabel="Angular spacing (degrees)",
        ylabel="Gaussian RMS",
        title="C: spatial convergence",
    )
    for method, xx, keys in [
        ("BE", [30, 1, 0.5], ["implicit_30", "implicit_1", "implicit_0.5"]),
        ("FE", [0.8, 0.2, 0.05], ["explicit_0.8", "explicit_0.2", "explicit_0.05"]),
    ]:
        axes[1].loglog(
            xx,
            [
                synthetic["temporal_convergence"][k]["RMS_to_exact_semidiscrete"]
                for k in keys
            ],
            "o-",
            label=method,
        )
    axes[1].set(
        xlabel="BE days / FE CFL",
        ylabel="RMS vs exact upwind ODE",
        title="Temporal convergence",
    )
    axes[1].legend()
    names = ["A0", "A1", "B1", "B2", "C1"]
    axes[2].bar(names, [result[n]["cost"]["seconds"] for n in names])
    axes[2].set(ylabel="Integration seconds", title="Regional two-year cost")
    fig.savefig(output / "convergence_runtime.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
    for ax, case in zip(
        axes.ravel(), ["A0", "A1", "B1", "B2", "C1", "ERA5"], strict=True
    ):
        im = ax.pcolormesh(
            inputs["longitude"],
            inputs["latitude"],
            inputs["observed"][-1] if case == "ERA5" else frames[case][-1],
            vmin=-1,
            vmax=1,
            cmap="RdBu_r",
            shading="nearest",
        )
        ax.set(
            title=f"{case}: December 1980",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        fig.colorbar(im, ax=ax, label="K")
    fig.savefig(output / "regional_SST.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
    pairs = [
        ("A1", "A0"),
        ("B1", "A0"),
        ("B2", "A0"),
        ("C1", "A0"),
        ("C1", "B2"),
        ("C1", "C_held_boundary"),
    ]
    for ax, (a, b) in zip(axes.ravel(), pairs, strict=True):
        im = ax.pcolormesh(
            inputs["longitude"],
            inputs["latitude"],
            frames[a][-1] - frames[b][-1],
            vmin=-0.2,
            vmax=0.2,
            cmap="RdBu_r",
            shading="nearest",
        )
        ax.set(
            title=f"{a} − {b}\nDecember 1980",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        fig.colorbar(im, ax=ax, label="K")
    fig.savefig(output / "scheme_differences.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), constrained_layout=True)
    for case in ["A0", "A1", "B1", "B2", "C1"]:
        vals = result[case]["assessment"]
        axes[0, 0].plot(vals["vs_ERA5"]["monthly_RMSE"], label=case)
        axes[0, 1].plot(vals["vs_control"]["regional_mean"], label=case)
        axes[1, 0].plot(vals["vs_control"]["spatial_variance"], label=case)
        axes[1, 1].plot(
            list(result[case]["buffer_RMS_vs_control"].values()), label=case
        )
    obsref = result["A0"]["assessment"]["vs_ERA5"]
    axes[0, 1].plot(obsref["reference_regional_mean"], "k--", label="ERA5")
    axes[1, 0].plot(obsref["reference_spatial_variance"], "k--", label="ERA5")
    for ax, title in zip(
        axes.ravel(),
        [
            "ERA5 RMSE (K), January excluded",
            "Regional anomaly mean (K)",
            "Spatial variance (K²)",
            "RMS vs control by boundary-ring distance (K)",
        ],
        strict=True,
    ):
        ax.set_title(title)
        ax.legend()
    for ax in axes.ravel()[:3]:
        ax.set_xticks(
            [0, 5, 11, 17, 22],
            ["Feb 1979", "Jul 1979", "Jan 1980", "Jul 1980", "Dec 1980"],
        )
        ax.tick_params(axis="x", labelrotation=20)
    axes[1, 1].set_xlabel("Cell-centre distance from nearest boundary")
    fig.savefig(output / "skill_variance_boundaries.png", dpi=150)
    plt.close(fig)


def compare(output, pilot):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    metadata = prepare_inputs(output, pilot)
    run_benchmarks(output)
    for case in CASES:
        print("Running regional case", case, flush=True)
        case_started = perf_counter()
        subprocess.run(
            [
                sys.executable,
                "-m",
                "ssta_model.analysis.advection_comparison",
                "--worker",
                case,
                "--output",
                str(output),
            ],
            check=True,
        )
        cost_path = output / f"{case}.json"
        cost = json.loads(cost_path.read_text())
        cost["process_elapsed_including_startup_seconds"] = (
            perf_counter() - case_started
        )
        cost_path.write_text(json.dumps(cost, indent=2))
    result = summarize(output)
    (output / "completion.json").write_text(
        json.dumps(
            {
                "selected_domain": metadata["selection"],
                "cases": list(CASES),
                "inputs_unchanged": result["inputs_unchanged"],
            },
            indent=2,
        )
    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker", choices=list(CASES), required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    worker(a.output, a.worker)
