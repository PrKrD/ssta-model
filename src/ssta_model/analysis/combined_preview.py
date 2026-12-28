"""Controlled real-input coupling preflight and paired full-workflow diagnostics."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.ekman_mean_gradient import statistics
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.ekman_mean_gradient import load_heating, prepare_heating
from ssta_model.data.obduction import load_obduction, prepare_obduction
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.data.wind_stress import load_faces, monthly_faces, prepare_faces
from ssta_model.interactive import DEFAULT_GAMMA
from ssta_model.interactive_preview import verify_result
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms


def preflight(root):
    root = Path(root)
    target = root / "runs/combined_preview_validation"
    target.mkdir(parents=True, exist_ok=True)
    path = target / "preflight.json"
    if path.exists():
        raise FileExistsError("Existing preflight evidence preserved")
    cache, base, _ = prepare_cache(root)
    wind_folder, wind_manifest = prepare_faces(root, cache, base["identity"])
    heat_folder, heat_manifest = prepare_heating(root, cache, base["identity"])
    legacy_folder, _ = prepare_obduction(root, cache, base["identity"])
    kernel, engine = load_kernel(root / "runs/advection_kernel_cache")
    report = {
        "static_identity": base["identity"],
        "wind_identity": wind_manifest["identity"],
        "heat_identity": heat_manifest["identity"],
        "engine": engine,
        "hemispheres": {},
    }
    for h in ["north", "south"]:
        data, g, _ = load_cached(cache, h)
        f = np.einsum("k,kij->ij", data["pcs"][1], data["beta"])
        heating = load_heating(heat_folder, h, heat_manifest)
        data["ekman_mean_gradient_support_fraction"] = heating["support_fraction"]
        q = np.einsum("k,kij->ij", data["pcs"][1], heating["coefficient"])
        wind = load_faces(wind_folder, h)
        east, south = monthly_faces(wind, data["pcs"][1], data["east"], data["south"])
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            east,
            south,
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        e = paired_exchange(grid, data["area"], data["H"])
        mean_grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        mean_e = paired_exchange(mean_grid, data["area"], data["H"])
        # Algebra independently uses one reconstructed face tracer and one state.
        rng = np.random.default_rng(29)
        forms = temperature_forms(
            grid, rng.normal(size=len(grid.active)), rng.normal(size=len(grid.flux))
        )
        np.testing.assert_allclose(*forms, rtol=1e-12, atol=1e-7)
        current, following = monthly_faces(
            wind, data["pcs"][2], data["east"], data["south"]
        )
        next_grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            current,
            following,
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        next_e = paired_exchange(next_grid, data["area"], data["H"])
        assert not np.array_equal(e["lambda"], next_e["lambda"], equal_nan=True)
        legacy = load_obduction(legacy_folder, h)
        common = e["supported"] & legacy["obduction_supported"]
        fields = {}
        budgets = {}
        for days in [7, 3, 1]:
            step = diffusion_stepper(g, data, DEFAULT_GAMMA, 1000.0)
            control, _ = advance_month(
                data,
                step,
                None,
                data["initial"],
                f,
                "1979-02",
                DEFAULT_GAMMA,
                ekman_mean_gradient=q,
                max_days=days,
            )
            step = diffusion_stepper(
                g,
                data,
                DEFAULT_GAMMA,
                1000.0,
                np.where(e["supported"], e["lambda"], 0.0),
            )
            fields[days], budgets[str(days)] = advance_month(
                dict(data, east=east, south=south),
                step,
                grid,
                data["initial"],
                f,
                "1979-02",
                DEFAULT_GAMMA,
                data["initial"],
                control,
                ekman_mean_gradient=q,
                max_days=days,
                paired_exchange=e,
            )
        # Task 2A's validated first monthly field must remain exactly reproducible.
        step = diffusion_stepper(g, data, DEFAULT_GAMMA, 1000.0)
        control, _ = advance_month(
            data,
            step,
            None,
            data["initial"],
            f,
            "1979-02",
            DEFAULT_GAMMA,
            ekman_mean_gradient=q,
        )
        no_obduction, _ = advance_month(
            data,
            step,
            grid,
            data["initial"],
            f,
            "1979-02",
            DEFAULT_GAMMA,
            data["initial"],
            control,
            ekman_mean_gradient=q,
        )
        with xr.open_dataset(
            root / f"runs/ekman_mean_gradient_validation/enabled/model/{h}.nc"
        ) as old:
            np.testing.assert_array_equal(
                no_obduction.astype("f4"), old.sst_anomaly.values[1]
            )
        info = {
            "active_area_m2": float(data["area"][data["active"]].sum()),
            "supported_area_m2": float(data["area"][e["supported"]].sum()),
            "boundary_adjacent_area_m2": float(
                data["area"][e["boundary_adjacent"]].sum()
            ),
            "monthly_paired_Su_m_s": statistics(e["S_u"], data["area"], e["supported"]),
            "mean_paired_lambda_s_1": statistics(
                mean_e["lambda"], data["area"], e["supported"]
            ),
            "legacy_lambda_s_1": statistics(
                legacy["obduction_lambda"], data["area"], legacy["obduction_supported"]
            ),
            "paired_mean_minus_legacy_lambda_s_1": statistics(
                mean_e["lambda"] - legacy["obduction_lambda"], data["area"], common
            ),
            "lambda_PC_change_from_mean_s_1": statistics(
                e["lambda"] - mean_e["lambda"], data["area"], e["supported"]
            ),
            "lambda_next_month_change_s_1": statistics(
                next_e["lambda"] - e["lambda"], data["area"], e["supported"]
            ),
            "timestep_difference_K": {
                f"{days}_minus_1": statistics(
                    fields[days] - fields[1], data["area"], data["active"]
                )
                for days in [7, 3]
            },
            "budgets": budgets,
            "Task2A_February_bitwise_reproduced": True,
        }
        report["hemispheres"][h] = info
    path.write_text(json.dumps(report, indent=2, allow_nan=False))
    return report


def compare(root, combined, advection):
    root = Path(root)
    combined, advection = Path(combined), Path(advection)
    for p in [combined, advection]:
        if not verify_result(p):
            raise ValueError("Completed run integrity failed")
    report = {
        "runs": {"combined": str(combined), "advection": str(advection)},
        "hemispheres": {},
    }
    for h in ["north", "south"]:
        with (
            xr.open_dataset(combined / f"model/{h}.nc") as on,
            xr.open_dataset(advection / f"model/{h}.nc") as off,
        ):
            a, b = on.sst_anomaly.values, off.sst_anomaly.values
            np.testing.assert_array_equal(a[0], b[0])
            np.testing.assert_array_equal(on.control_boundary, off.control_boundary)
            assert np.isfinite(a[:, on.active.values == 1]).all()
            area = on.area.values
            active = on.active.values == 1
            support = on.paired_supported.values == 1
            fields = {
                k: on[f"paired_{k}"].values
                for k in ["divergence_m3_s", "up_m3_s", "down_m3_s", "lambda", "S_u"]
            }
            np.testing.assert_array_equal(
                fields["divergence_m3_s"][1:, support],
                (fields["up_m3_s"] - fields["down_m3_s"])[1:, support],
            )
            report["hemispheres"][h] = {
                "active_area_m2": float(area[active].sum()),
                "supported_area_m2": float(area[support].sum()),
                "combined_minus_advection_K": statistics(
                    a[1:] - b[1:],
                    np.broadcast_to(area, a[1:].shape),
                    np.broadcast_to(active, a[1:].shape),
                ),
                "final_difference_K": statistics(a[-1] - b[-1], area, active),
                "monthly_exchange": [
                    {"month": str(m), **statistics(v, area, support)}
                    for m, v in zip(on.month.values[1:], fields["S_u"][1:])
                ],
                "maximum_lambda_s_1": float(np.nanmax(fields["lambda"])),
                "minimum_SST_K": float(np.nanmin(a)),
                "maximum_SST_K": float(np.nanmax(a)),
            }
    cache, _, _ = prepare_cache(root)
    era = np.load(cache / "era5.npy")
    area = np.load(cache / "display_area.npy")
    report["retrospective_ERA5"] = {}
    for name, folder, prefix in [
        ("combined", combined, "display"),
        ("advection", advection, "display"),
        ("surface_control", combined, "display/control"),
    ]:
        m = json.loads((folder / prefix / "manifest.json").read_text())
        field = np.stack(
            [
                np.fromfile(folder / prefix / f["file"], dtype="<f4").reshape(2, -1)[0]
                for f in m["frames"]
            ]
        )[1:]
        obs = era[1:]
        valid = np.isfinite(field) & np.isfinite(obs) & (area > 0)
        weights = np.broadcast_to(area, field.shape)
        stats = statistics(field - obs, weights, valid)
        mean = np.average(field[valid], weights=weights[valid])
        stats["model_variance_K2"] = float(
            np.average((field[valid] - mean) ** 2, weights=weights[valid])
        )
        obs_mean = np.average(obs[valid], weights=weights[valid])
        stats["ERA5_variance_K2"] = float(
            np.average((obs[valid] - obs_mean) ** 2, weights=weights[valid])
        )
        stats["correlation"] = float(
            np.sum(weights[valid] * (field[valid] - mean) * (obs[valid] - obs_mean))
            / np.sqrt(
                np.sum(weights[valid] * (field[valid] - mean) ** 2)
                * np.sum(weights[valid] * (obs[valid] - obs_mean) ** 2)
            )
        )
        report["retrospective_ERA5"][name] = stats
    report["budgets"] = {
        name: json.loads((folder / "summary.json").read_text())["diagnostics"]
        for name, folder in [("combined", combined), ("advection", advection)]
    }
    path = root / "runs/combined_preview_validation/comparison.json"
    if path.exists():
        raise FileExistsError("Existing comparison evidence preserved")
    path.write_text(json.dumps(report, indent=2, allow_nan=False))
    return report


def surface_reference(root, surface):
    """Retrospective metrics for an explicitly atmospheric-only surface control."""
    root, surface = Path(root), Path(surface)
    if not verify_result(surface):
        raise ValueError("Surface reference integrity failed")
    cache, _, _ = prepare_cache(root)
    era = np.load(cache / "era5.npy")[1:]
    area = np.load(cache / "display_area.npy")
    manifest = json.loads((surface / "display/manifest.json").read_text())
    p = manifest["parameters"]
    if (
        p["advection"]
        or p["obduction"]
        or p["ekman_mean_gradient"]
        or not p["atmospheric_forcing"]
    ):
        raise ValueError("Expected atmospheric-only surface/damping/diffusion control")
    field = np.stack(
        [
            np.fromfile(surface / "display" / f["file"], dtype="<f4").reshape(2, -1)[0]
            for f in manifest["frames"]
        ]
    )[1:]
    valid = np.isfinite(field) & np.isfinite(era) & (area > 0)
    weights = np.broadcast_to(area, field.shape)
    stats = statistics(field - era, weights, valid)
    mean = np.average(field[valid], weights=weights[valid])
    stats["model_variance_K2"] = float(
        np.average((field[valid] - mean) ** 2, weights=weights[valid])
    )
    return stats
