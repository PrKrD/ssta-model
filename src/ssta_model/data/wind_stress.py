"""Import verified annual joint stress fits and prepare fixed-support Ekman faces.

NH/SH predictors are alternatives: each is used only in its own model hemisphere.
No regressions are fitted and no monthly full-history cube is constructed.

Notes notation: mean V_Ek and anomalous V'_Ek are depth-integrated m²/s.
Saved M_x/M_y and internal mx/my identifiers retain their original schemas.
"""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.paths import resolve_path
from ssta_model.physics.masked_advection import supported_geometry

from .prepare import checksum
from .preview import block_layout, cache_identity
from .preview_cache import load_cached

EXTERNAL = "data/raw/atmosphere/mslp_wind_stress_regression"


def validate_fit(dataset, hemisphere, component, latitude=None, longitude=None):
    expected = {
        "hemisphere": hemisphere,
        "target": component + "_stress",
        "method": "joint",
        "first_month": "1979-01",
        "last_month": "2026-10",
        "n_samples": 574,
        "pilot": 0,
        "native_resolution_primary": 1,
    }
    for name, value in expected.items():
        if dataset.attrs.get(name) != value:
            raise ValueError(f"Incompatible stress fit {name}: expected {value}")
    if dataset.coefficient.dims != (
        "mode",
        "latitude",
        "longitude",
    ) or not np.array_equal(dataset.mode, np.arange(1, 13)):
        raise ValueError(
            "Select original annual joint modes 1–12; no implicit fit selection"
        )
    if (
        dataset.coefficient.attrs.get("units") != "N m-2 per EOF-training PC SD"
        or dataset.intercept.attrs.get("units") != "N m-2"
    ):
        raise ValueError("Stress regression units differ")
    if (
        dataset.attrs.get("pc_scaling")
        != "original EOF-training sample SD; regression-sample centring only"
    ):
        raise ValueError("PC scaling convention differs")
    if latitude is not None and (
        not np.array_equal(dataset.latitude, latitude)
        or not np.array_equal(dataset.longitude, longitude)
    ):
        raise ValueError(
            "Stress regression spatial coordinates differ; no alignment permitted"
        )


def import_sources(root, upstream):
    root, upstream = Path(root).resolve(), Path(upstream).resolve()
    destination = resolve_path(root, EXTERNAL)
    paths = {
        f"{h}_{c}.nc": upstream
        / f"backend/diagnostics/mslp_surface_regression/{long}_hemisphere/joint/{c}_stress.nc"
        for h, long in [("north", "northern"), ("south", "southern")]
        for c in ["eastward", "northward"]
    }
    paths.update(
        {
            f"{h}_pc_diagnostics.nc": upstream
            / f"backend/diagnostics/mslp_surface_regression/reports/{h}_pc_diagnostics.nc"
            for h in ["north", "south"]
        }
    )
    size = sum(p.stat().st_size for p in paths.values())
    if shutil.disk_usage(root).free < size * 2:
        raise OSError(
            "Insufficient disk space for exact imports and compact working faces"
        )
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as mean:
        for h in ["north", "south"]:
            with (
                xr.open_dataset(paths[h + "_pc_diagnostics.nc"]) as pc,
                xr.open_dataset(
                    resolve_path(root, f"data/processed/{h}_pcs.nc")
                ) as existing,
            ):
                if (
                    pc.attrs.get("scaling")
                    != "original EOF-training sample SD; no restandardisation"
                ):
                    raise ValueError("Original PC scaling not declared")
                np.testing.assert_array_equal(pc.mode, np.arange(1, 13))
                np.testing.assert_array_equal(pc.time, existing.time)
                np.testing.assert_array_equal(
                    pc.standardized_pc, existing.standardized_pc
                )
                np.testing.assert_allclose(
                    pc.standardized_pc.std("time", ddof=1), 1, rtol=0, atol=1e-10
                )
                np.testing.assert_allclose(
                    pc.standardized_pc.mean("time"), 0, rtol=0, atol=1e-10
                )
            for component in ["eastward", "northward"]:
                with xr.open_dataset(paths[f"{h}_{component}.nc"]) as fit:
                    validate_fit(fit, h, component, mean.latitude, mean.longitude)
    records = {
        name: {"source": str(p), "bytes": p.stat().st_size, "sha256": checksum(p)}
        for name, p in paths.items()
    }
    # Inputs are copied only after identity, metadata, existing copies and space checks.
    destination.mkdir(parents=True, exist_ok=True)
    for name, path in paths.items():
        target = destination / name
        if target.exists():
            if checksum(target) != records[name]["sha256"]:
                raise ValueError("Existing imported source differs: " + name)
        else:
            duplicates = [
                p
                for p in (resolve_path(root, "data")).rglob(name)
                if p != target
                and p.is_file()
                and checksum(p) == records[name]["sha256"]
            ]
            if duplicates:
                raise ValueError(
                    "Required source already imported elsewhere: " + str(duplicates[0])
                )
            shutil.copy2(path, target)
        if (
            checksum(target) != records[name]["sha256"]
            or checksum(path) != records[name]["sha256"]
        ):
            raise RuntimeError("Import checksum mismatch")
    code = [
        "backend/MSLP_EOF.md",
        "backend/MSLP_SURFACE_REGRESSION.md",
        "backend/app/mslp_eof.py",
        "backend/app/mslp_surface_regression.py",
    ]
    manifest = {
        "sources": records,
        "total_source_bytes": size,
        "upstream_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=upstream, text=True
        ).strip(),
        "upstream_code_sha256": {p: checksum(upstream / p) for p in code},
        "selection": "annual joint coefficient(mode=1..12); no seasonal or individual fits; NH predictor only north, SH only south",
        "pc_verification": "Exact values/mode order/time coordinates against current processed PCs; original signs/scaling unchanged",
        "convention": "slope-only monthly anomalies; intercept and monthly climatology preserved in original imports but not added at runtime",
    }
    (destination / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest


def sum_faces(east, south, latitude, longitude):
    """Sum native boundary-face volume fluxes, exactly as preview_inputs(factor=2)."""
    _, _, _, rows = block_layout(latitude, longitude, 2)
    return (
        np.stack([east[group][:, 1::2].sum(axis=0) for group in rows]),
        np.stack([south[group[-1]].reshape(-1, 2).sum(axis=1) for group in rows]),
    )


def monthly_faces(prepared, pc, mean_east, mean_south):
    """Fixed mean + linear native-flux anomaly; no mean/climatology/intercept twice."""
    east = mean_east + reconstruct_month(pc, prepared["east_coefficient"])
    south = mean_south + reconstruct_month(pc, prepared["south_coefficient"])
    return east, south


def prepare_faces(root, base_cache, base_identity):
    root, base_cache = Path(root), Path(base_cache)
    external = resolve_path(root, EXTERNAL)
    provenance = json.loads((external / "manifest.json").read_text())
    paths = [external / name for name in provenance["sources"]]
    fingerprints = {p.name: checksum(p) for p in paths}
    if any(
        fingerprints[name] != record["sha256"]
        for name, record in provenance["sources"].items()
    ):
        raise ValueError("Imported stress source identity changed")
    identity = cache_identity(
        {
            "schema": "annual-PC-native-face-sums-v1",
            "base": base_identity,
            "sources": fingerprints,
            "code": checksum(Path(__file__)),
        }
    )
    folder = resolve_path(root, "data/processed/pc_ekman") / identity
    if (folder / "manifest.json").is_file():
        manifest = json.loads((folder / "manifest.json").read_text())
        if not all(
            checksum(folder / p) == sha for p, sha in manifest["products"].items()
        ):
            raise ValueError("PC Ekman face input integrity failed")
        return folder, manifest
    folder.mkdir(parents=True, exist_ok=False)
    report = {}
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as source:
        for h in ["north", "south"]:
            data, _, _ = load_cached(base_cache, h)
            latitude = (
                np.arange(90, 19.9, -0.25)
                if h == "north"
                else np.arange(-20, -90.1, -0.25)
            )
            mean = source.sel(latitude=latitude).load()
            active = mean.model_active.values == 1
            ocean = mean.ocean.values == 1
            H = mean.H.values
            area = mean.model_cell_area.values
            coefficients = []
            intercepts = []
            for component in ["eastward", "northward"]:
                with xr.open_dataset(external / f"{h}_{component}.nc") as original:
                    validate_fit(
                        original, h, component, source.latitude, source.longitude
                    )
                    fit = original.sel(latitude=latitude)
                    coefficients.append(fit.coefficient.values)
                    intercepts.append(float(np.nanmax(abs(fit.intercept.values))))
            tx, ty = coefficients
            u, v = (mean.u_geo + mean.u_Ek).values, (mean.v_geo + mean.v_Ek).values
            common = np.isfinite(tx).all(axis=0) & np.isfinite(ty).all(axis=0)
            missing = active & np.isfinite(u) & np.isfinite(v) & ~common
            if missing.any():
                raise ValueError(
                    f"{h}: regression misses {missing.sum()} mean-flow cells; domain/stencil policy requires review"
                )
            faces = []
            for k in range(12):
                mx, my, _ = ekman_pumping(
                    tx[k], ty[k], latitude, mean.longitude.values, ocean=ocean
                )
                geometry = supported_geometry(
                    latitude,
                    area,
                    H,
                    np.where(common & np.isfinite(u), mx / H, np.nan),
                    np.where(common & np.isfinite(v), my / H, np.nan),
                    ocean,
                    active,
                )
                ef, sf = sum_faces(
                    geometry["east"], geometry["south"], latitude, mean.longitude.values
                )
                faces.append((ef, sf))
            east, south = (
                np.stack([p[0] for p in faces]),
                np.stack([p[1] for p in faces]),
            )
            # Source support is static across every mode and month, including exterior faces.
            if not np.array_equal(
                np.isfinite(east).all(0), np.isfinite(data["east"])
            ) or not np.array_equal(
                np.isfinite(south).all(0), np.isfinite(data["south"])
            ):
                raise ValueError(
                    "Dynamic face support differs from mean; do not silently change MUSCL boundaries"
                )
            np.savez(
                folder / f"{h}.npz",
                east_coefficient=east,
                south_coefficient=south,
                core=data["core"],
            )
            report[h] = {
                "missing_mean_vector_cells": int(missing.sum()),
                "core_cells": int(data["core"].sum()),
                "core_area_m2": float(data["area"][data["core"]].sum()),
                "active_area_m2": float(data["area"][data["active"]].sum()),
                "intercept_max_abs_N_m2": dict(
                    zip(["eastward", "northward"], intercepts)
                ),
            }
    manifest = {
        "identity": identity,
        "base_identity": base_identity,
        "sources": fingerprints,
        "source_provenance": provenance,
        "hemispheres": report,
        "products": {p.name: checksum(p) for p in folder.glob("*.npz")},
        "units": "m3 s-1 per original standardized PC unit on coarse boundary faces",
        "support": "exactly identical finite native/coarse faces and fixed MUSCL core to selected mean inputs; incomplete anomalies are errors, never zero",
    }
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return folder, manifest


def load_faces(folder, hemisphere):
    with np.load(Path(folder) / f"{hemisphere}.npz") as source:
        return {name: source[name] for name in source.files}


def diagnose_month(root, hemisphere, pc):
    """Native monthly Ekman/pumping/Su diagnostics only; never an obduction rate."""
    root = Path(root)
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as full:
        latitude = full.latitude.values
        indices = np.flatnonzero(
            latitude >= 19.75 if hemisphere == "north" else latitude <= -19.75
        )
        mean = full.isel(latitude=indices).load()
    anomaly = []
    for component in ["eastward", "northward"]:
        with xr.open_dataset(
            resolve_path(root, EXTERNAL) / f"{hemisphere}_{component}.nc"
        ) as fit:
            anomaly.append(
                reconstruct_month(pc, fit.coefficient.isel(latitude=indices).values)
            )
    mx, my, w = ekman_pumping(
        mean.tau_x.values + anomaly[0],
        mean.tau_y.values + anomaly[1],
        mean.latitude.values,
        mean.longitude.values,
        ocean=mean.ocean.values == 1,
    )
    from ssta_model.analysis.circulation import subduction

    return {
        "M_x": mx,
        "M_y": my,
        "w_Ek": w,
        "S_u_diagnostic_only": subduction(mean.S_geo.values, w),
        "latitude": mean.latitude.values,
        "longitude": mean.longitude.values,
    }
