"""Bounded preflight and read-only paired mean-gradient heating diagnostics."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.ekman_mean_gradient import load_heating, prepare_heating
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.data.wind_stress import load_faces, monthly_faces, prepare_faces
from ssta_model.interactive import DEFAULT_GAMMA
from ssta_model.interactive_preview import verify_result
from ssta_model.paths import resolve_path
from ssta_model.physics.masked_advection import MaskedMUSCL


def statistics(values, area, support):
    use = support & np.isfinite(values) & (area > 0)
    v, w = values[use], area[use]
    if not len(v):
        raise ValueError("Empty diagnostic support")
    return {
        "area_m2": float(w.sum()),
        "cells": int(use.sum()),
        "mean": float(np.average(v, weights=w)),
        "rms": float(np.sqrt(np.average(v * v, weights=w))),
        "minimum": float(v.min()),
        "maximum": float(v.max()),
        "positive_area_fraction": float(w[v > 0].sum() / w.sum()),
        "negative_area_fraction": float(w[v < 0].sum() / w.sum()),
        "zero_area_fraction": float(w[v == 0].sum() / w.sum()),
    }


def preflight(root):
    root = Path(root)
    target = root / "runs/ekman_mean_gradient_validation"
    target.mkdir(exist_ok=True, parents=True)
    path = target / "preflight.json"
    if path.exists():
        raise FileExistsError("Existing preflight evidence preserved")
    cache, base, _ = prepare_cache(root)
    folder, manifest = prepare_heating(root, cache, base["identity"])
    wind_folder, _ = prepare_faces(root, cache, base["identity"])
    kernel, engine = load_kernel(root / "runs/advection_kernel_cache")
    result = {"preparation": manifest, "engine": engine, "hemispheres": {}}
    for h in ["north", "south"]:
        data, geometry, _ = load_cached(cache, h)
        heating = load_heating(folder, h, manifest)
        data["ekman_mean_gradient_support_fraction"] = heating["support_fraction"]
        q = np.einsum("k,kij->ij", data["pcs"][1], heating["coefficient"])
        atmospheric = np.einsum("k,kij->ij", data["pcs"][1], data["beta"])
        stepper = diffusion_stepper(geometry, data, DEFAULT_GAMMA, 1000.0)
        control_before = data["initial"]
        control_after, _ = advance_month(
            data,
            stepper,
            None,
            control_before,
            atmospheric,
            "1979-02",
            DEFAULT_GAMMA,
            ekman_mean_gradient=q,
        )
        east, south = monthly_faces(
            load_faces(wind_folder, h), data["pcs"][1], data["east"], data["south"]
        )
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            east,
            south,
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        new, budget = advance_month(
            data,
            stepper,
            grid,
            control_before,
            atmospheric,
            "1979-02",
            DEFAULT_GAMMA,
            control_before,
            control_after,
            ekman_mean_gradient=q,
        )
        assert np.isfinite(new[data["active"]]).all()
        expected = 28 * 86400 * float(np.nansum(data["area"] * q))
        np.testing.assert_allclose(
            budget["ekman_mean_gradient_J"], expected, rtol=1e-14
        )
        assert budget["whole_step_relative_budget"] < 1e-8
        result["hemispheres"][h] = {
            "forcing_W_m2": statistics(q, data["area"], data["active"]),
            "budget": budget,
        }
    path.write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def paired_comparison(root, enabled, disabled):
    """Compare actual monthly states, excluding identical initialization from skill."""
    root, enabled, disabled = Path(root), Path(enabled), Path(disabled)
    if not verify_result(enabled) or not verify_result(disabled):
        raise ValueError("Both full preview products must pass integrity checks")
    report = {
        "runs": {"enabled": str(enabled), "disabled": str(disabled)},
        "hemispheres": {},
    }
    all_fields, all_area, all_q, all_fractions = [], [], [], []
    cache, _, _ = prepare_cache(root)
    era = np.load(cache / "era5.npy")
    display_area = np.load(cache / "display_area.npy")
    for h in ["north", "south"]:
        with (
            xr.open_dataset(enabled / f"model/{h}.nc") as on,
            xr.open_dataset(disabled / f"model/{h}.nc") as off,
        ):
            p_on, p_off = [json.loads(s.attrs["parameters_json"]) for s in [on, off]]
            assert p_on["ekman_mean_gradient"] and not p_off["ekman_mean_gradient"]
            assert not p_on["obduction"] and p_on["ekman_forcing"] == "pc"
            for key in p_off:
                if key != "ekman_mean_gradient":
                    assert p_off[key] == p_on[key], key
            assert np.array_equal(on.active, off.active) and np.array_equal(
                on.H, off.H, equal_nan=True
            )
            a, b = on.sst_anomaly.values, off.sst_anomaly.values
            np.testing.assert_array_equal(a[0], b[0])
            active = on.active.values == 1
            assert np.isfinite(a[:, active]).all() and np.isfinite(b[:, active]).all()
            difference = a - b
            area = on.area.values
            q = on.ekman_mean_gradient_forcing.values
            fraction = on.ekman_mean_gradient_support_fraction.values
            report["hemispheres"][h] = {
                "SST_enabled_minus_disabled_K": statistics(
                    difference[1:],
                    np.broadcast_to(area, difference[1:].shape),
                    np.broadcast_to(active, difference[1:].shape),
                ),
                "final_SST_difference_K": statistics(difference[-1], area, active),
                "monthly_forcing_W_m2": [statistics(v, area, active) for v in q[1:]],
                "forcing_W_m2": statistics(
                    q[1:],
                    np.broadcast_to(area, q[1:].shape),
                    np.broadcast_to(active, q[1:].shape),
                ),
                "active_area_m2": float(area[active].sum()),
                "native_supported_area_m2": float(
                    np.sum(area[active] * fraction[active])
                ),
            }
            all_fields.append(difference[1:].reshape(23, -1))
            all_area.append(np.where(active, area, 0).ravel())
            all_q.append(q[1:].reshape(23, -1))
            all_fractions.append(fraction.ravel())
    area = np.concatenate(all_area)
    delta, q = np.concatenate(all_fields, axis=1), np.concatenate(all_q, axis=1)
    report["global"] = {
        "SST_enabled_minus_disabled_K": statistics(
            delta,
            np.broadcast_to(area, delta.shape),
            np.broadcast_to(area > 0, delta.shape),
        ),
        "forcing_W_m2": statistics(
            q, np.broadcast_to(area, q.shape), np.broadcast_to(area > 0, q.shape)
        ),
        "active_area_m2": float(area.sum()),
        "native_supported_area_m2": float(
            np.nansum(area * np.concatenate(all_fractions))
        ),
    }
    # Independent native coefficient reconstruction, before coarse averaging.
    preparation = json.loads((enabled / "summary.json").read_text())["parameters"][
        "ekman_mean_gradient_identity"
    ]
    folder = root / "runs/application_cache/ekman_mean_gradient" / preparation
    native_pooled = []
    for h in ["north", "south"]:
        data, _, _ = load_cached(cache, h)
        with (
            xr.open_dataset(folder / f"{h}_native.nc") as native,
            xr.open_dataset(
                resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
            ) as source,
            xr.open_dataset(enabled / f"model/{h}.nc") as output,
        ):
            coefficient = native.coefficient.values
            support = native.supported.values == 1
            area_native = source.model_cell_area.sel(latitude=native.latitude).values
            monthly = []
            for i, pc in enumerate(data["pcs"][1:24], 1):
                q_native = np.einsum("k,kij->ij", pc, coefficient)
                stats = statistics(q_native, area_native, support)
                monthly.append(stats)
                native_heat = np.sum(area_native[support] * q_native[support])
                coarse_heat = np.nansum(
                    data["area"] * output.ekman_mean_gradient_forcing.values[i]
                )
                np.testing.assert_allclose(
                    native_heat, coarse_heat, rtol=1e-12, atol=1.0
                )
            weight = monthly[0]["area_m2"]
            pooled = {
                "area_m2": weight,
                "rms": float(np.sqrt(np.mean([m["rms"] ** 2 for m in monthly]))),
                "mean": float(np.mean([m["mean"] for m in monthly])),
                "positive_area_fraction": float(
                    np.mean([m["positive_area_fraction"] for m in monthly])
                ),
                "negative_area_fraction": float(
                    np.mean([m["negative_area_fraction"] for m in monthly])
                ),
                "minimum": min(m["minimum"] for m in monthly),
                "maximum": max(m["maximum"] for m in monthly),
            }
            report["hemispheres"][h]["native_forcing_W_m2"] = pooled
            report["hemispheres"][h]["monthly_native_forcing_W_m2"] = monthly
            native_pooled.append(pooled)
    native_area = sum(m["area_m2"] for m in native_pooled)
    report["global"]["native_forcing_W_m2"] = {
        "area_m2": native_area,
        "rms": float(
            np.sqrt(
                sum(m["area_m2"] * m["rms"] ** 2 for m in native_pooled) / native_area
            )
        ),
        **{
            key: sum(m["area_m2"] * m[key] for m in native_pooled) / native_area
            for key in ["mean", "positive_area_fraction", "negative_area_fraction"]
        },
        "minimum": min(m["minimum"] for m in native_pooled),
        "maximum": max(m["maximum"] for m in native_pooled),
    }
    report["retrospective_ERA5"] = {}
    for label, folder in [("enabled", enabled), ("disabled", disabled)]:
        manifest = json.loads((folder / "display/manifest.json").read_text())
        assert (
            manifest["months"]
            == np.arange("1979-01", "1981-01", dtype="datetime64[M]")
            .astype(str)
            .tolist()
        )
        fields = np.stack(
            [
                np.fromfile(folder / "display" / f["file"], dtype="<f4").reshape(2, -1)[
                    0
                ]
                for f in manifest["frames"]
            ]
        )
        mask = np.isfinite(fields[1:]) & np.isfinite(era[1:]) & (display_area > 0)
        error = fields[1:] - era[1:]
        stats = statistics(error, np.broadcast_to(display_area, error.shape), mask)
        weights = np.broadcast_to(display_area, error.shape)[mask]
        a, b = fields[1:][mask], era[1:][mask]
        a, b = a - np.average(a, weights=weights), b - np.average(b, weights=weights)
        stats["weighted_correlation"] = float(
            np.sum(weights * a * b)
            / np.sqrt(np.sum(weights * a * a) * np.sum(weights * b * b))
        )
        report["retrospective_ERA5"][label] = stats
    summaries = {
        name: json.loads((folder / "summary.json").read_text())
        for name, folder in [("enabled", enabled), ("disabled", disabled)]
    }
    report["monthly_budget"] = {
        h: [
            {
                "month": str(month),
                **{
                    k: v
                    for k, v in record.items()
                    if k.endswith("_J") or k == "whole_step_relative_budget"
                },
            }
            for month, record in zip(
                np.arange("1979-02", "1981-01", dtype="datetime64[M]"),
                summaries["enabled"]["diagnostics"][h]["model"],
            )
        ]
        for h in ["north", "south"]
    }
    report["runtime"] = {
        name: {
            key: s[key]
            for key in ["identity", "parameters", "total_seconds", "peak_rss_bytes"]
        }
        for name, s in summaries.items()
    }
    path = root / "runs/ekman_mean_gradient_validation/comparison.json"
    if path.exists():
        raise FileExistsError("Existing comparison evidence preserved")
    path.write_text(json.dumps(report, indent=2, allow_nan=False))
    return report
