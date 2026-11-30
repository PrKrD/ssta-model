"""Strict-support volume-weighted zero-reservoir obduction, separate from advection."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.paths import cache_root, resolve_path

from .prepare import checksum
from .preview import cache_identity
from .preview_cache import load_cached

CLOSURE = "zero-subsurface-anomaly; max(-Su,0)/H; complete-active-child-support-v1"
RHO_CP = 1025.0 * 3990.0


def coarse_obduction(
    su, depth, area, active, support, mapping, coarse_area, coarse_depth
):
    """Sum A max(-Su,0), never average lambda or cancel opposing Su signs."""
    support = np.asarray(support, bool) & active
    if not np.all(
        np.isfinite(su[support]) & np.isfinite(depth[support]) & (depth[support] > 0)
    ):
        raise ValueError("Invalid declared obduction source support")
    n = coarse_area.size
    counts = np.bincount(mapping[active], minlength=n)
    valid_counts = np.bincount(mapping[support], minlength=n)
    complete = (counts > 0) & (counts == valid_counts)
    numerator = np.bincount(
        mapping[support],
        weights=area[support] * np.maximum(-su[support], 0),
        minlength=n,
    )
    volume = (coarse_area * coarse_depth).ravel()
    rate = np.full(n, np.nan)
    rate[complete] = numerator[complete] / volume[complete]
    supported_area = np.bincount(mapping[support], weights=area[support], minlength=n)
    fraction = np.full(n, np.nan)
    np.divide(supported_area, coarse_area.ravel(), out=fraction, where=counts > 0)
    shape = coarse_area.shape
    return {
        "obduction_lambda": rate.reshape(shape),
        "obduction_supported": complete.reshape(shape),
        "obduction_support_fraction": fraction.reshape(shape),
        "obduction_gamma": (RHO_CP * coarse_depth.ravel() * rate).reshape(shape),
        "obduction_positive": (complete & (rate > 0)).reshape(shape),
        "obduction_zero": (complete & (rate == 0)).reshape(shape),
        "obduction_unsupported": ((counts > 0) & ~complete).reshape(shape),
    }


def prepare_obduction(root, cache, static_identity):
    root, cache = Path(root), Path(cache)
    source = resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    specification = {
        "closure": CLOSURE,
        "static": static_identity,
        "circulation_sha256": checksum(source),
        "code": checksum(Path(__file__)),
    }
    identity = cache_identity(specification)
    folder = cache_root(root) / "obduction" / identity
    if (folder / "manifest.json").exists():
        manifest = json.loads((folder / "manifest.json").read_text())
        if not all(
            checksum(folder / p) == digest for p, digest in manifest["products"].items()
        ):
            raise ValueError("Obduction cache integrity failed")
        return folder, manifest
    folder.mkdir(parents=True, exist_ok=False)
    with xr.open_dataset(source) as original:
        for hemisphere in ["north", "south"]:
            data, _, _ = load_cached(cache, hemisphere)
            lat = (
                np.arange(90, 19.9, -0.25)
                if hemisphere == "north"
                else np.arange(-20, -90.1, -0.25)
            )
            native = (
                original[
                    [
                        "S_u",
                        "lambda_obd",
                        "gamma_obd",
                        "H",
                        "model_active",
                        "valid_S_u",
                        "model_cell_area",
                    ]
                ]
                .sel(latitude=lat)
                .load()
            )
            if (
                native.S_u.attrs.get("units") != "m s-1"
                or native.lambda_obd.attrs.get("units") != "s-1"
            ):
                raise ValueError(
                    "Obduction source units differ from verified convention"
                )
            active = native.model_active.values == 1
            support = active & (native.valid_S_u.values == 1)
            expected = (
                np.maximum(-native.S_u.values[support], 0) / native.H.values[support]
            )
            np.testing.assert_allclose(
                native.lambda_obd.values[support], expected, atol=0, rtol=2e-14
            )
            np.testing.assert_allclose(
                native.gamma_obd.values[support],
                RHO_CP * native.H.values[support] * expected,
                atol=0,
                rtol=2e-14,
            )
            fields = coarse_obduction(
                native.S_u.values,
                native.H.values,
                native.model_cell_area.values,
                active,
                support,
                data["native_mapping"],
                data["area"],
                data["H"],
            )
            np.savez(folder / f"{hemisphere}.npz", **fields)
    manifest = {
        "identity": identity,
        "specification": specification,
        "products": {p.name: checksum(p) for p in folder.glob("*.npz")},
    }
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return folder, manifest


def load_obduction(folder, hemisphere):
    with np.load(Path(folder) / f"{hemisphere}.npz") as archive:
        return {name: archive[name] for name in archive.files}
