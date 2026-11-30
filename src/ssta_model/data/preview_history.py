"""Read original PCs and monthly observations for a protected five-year baseline.

No fixed-input regeneration. The existing two-year cache is read and verified;
all new temporal comparison products live in the run's preparation directory.
"""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.data.prepare import checksum
from ssta_model.data.preview import cache_identity
from ssta_model.data.preview_cache import footprint_weights, load_cached
from ssta_model.paths import resolve_path

BASELINE_MONTHS = np.arange("1979-01", "1984-02", dtype="datetime64[M]")


def historical_pcs(source, hemisphere, months, prefix):
    if source.attrs.get("hemisphere") != hemisphere or not np.array_equal(
        source["mode"], np.arange(1, 13)
    ):
        raise ValueError("Original hemisphere and modes 1–12 required")
    times = source.time.values.astype("datetime64[M]")
    indices = np.searchsorted(times, months)
    if np.any(indices >= len(times)) or not np.array_equal(times[indices], months):
        raise ValueError("Missing or shifted historical PC months")
    pcs = source.standardized_pc.isel(time=indices).values
    if pcs.shape != (len(months), 12) or not np.isfinite(pcs).all():
        raise ValueError("Invalid original historical PCs")
    np.testing.assert_array_equal(pcs[: len(prefix)], prefix)
    return pcs


def prepare_history(root, destination, cache, static):
    root, destination = Path(root), Path(destination)
    destination.mkdir(parents=True, exist_ok=False)
    months = BASELINE_MONTHS.copy()
    with (root / "frontend/public/data/static/manifest.json").open() as stream:
        grid = json.load(stream)["grid"]
    keys = np.array([int(c["id"].removeprefix("comparison-")) for c in grid["cells"]])
    era = np.zeros((len(months), len(keys)), dtype="f8")
    valid_area = np.zeros_like(era)
    area = np.load(cache / "display_area.npy")
    pcs = {}
    missing = {}
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as circulation:
        for h in ["north", "south"]:
            data, _, _ = load_cached(cache, h)
            with xr.open_dataset(
                resolve_path(root, f"data/processed/{h}_pcs.nc")
            ) as source:
                pcs[h + "_pcs"] = historical_pcs(source, h, months, data["pcs"])
            with xr.open_dataset(
                resolve_path(root, f"data/processed/{h}_era5_ssta.nc")
            ) as source:
                latitude, longitude = source.latitude.values, source.longitude.values
                native = circulation.sel(latitude=latitude)
                active = native.model_active.values == 1
                weights = footprint_weights(
                    latitude,
                    longitude,
                    native.model_cell_area.values,
                    active,
                    np.arange(active.size).reshape(active.shape),
                    keys,
                )
                times = source.time.values.astype("datetime64[M]")
                indices = np.searchsorted(times, months)
                if np.any(indices >= len(times)) or not np.array_equal(
                    times[indices], months
                ):
                    raise ValueError("ERA5 monthly comparison calendar differs")
                missing[h] = []
                for i, index in enumerate(indices):
                    value = source.sst_anomaly.isel(time=int(index)).values
                    valid = active & np.isfinite(value)
                    missing[h].append(int((active & ~valid).sum()))
                    era[i] += weights @ np.where(valid, value, 0.0).ravel()
                    valid_area[i] += weights @ valid.ravel().astype(float)
    complete = (area[None] > 0) & (valid_area >= area[None] * (1 - 1e-12))
    values = np.full_like(era, np.nan)
    np.divide(era, area[None], out=values, where=complete)
    # Partial observation support remains unavailable, never silently renormalized.
    np.testing.assert_array_equal(values[:24].astype("f4"), np.load(cache / "era5.npy"))
    fraction = np.full_like(valid_area, np.nan)
    np.divide(valid_area, area[None], out=fraction, where=area[None] > 0)
    identity = cache_identity(
        {
            "schema": "baseline-history-v1",
            "static": static["identity"],
            "months": months.astype(str).tolist(),
            "code": checksum(Path(__file__)),
        }
    )
    np.savez_compressed(
        destination / "history.npz",
        months=months,
        era5=values,
        observation_fraction=fraction,
        **pcs,
    )
    manifest = {
        "identity": identity,
        "static_identity": static["identity"],
        "sources": static["sources"],
        "months": months.astype(str).tolist(),
        "original_pc_prefix_bitwise_match": True,
        "first_24_ERA5_display_states_bitwise_match": True,
        "missing_native_observations": missing,
        "comparison_policy": "Only complete active wet-footprint observation tiles; partial ocean support missing, never filled or renormalized",
        "products": {"history.npz": checksum(destination / "history.npz")},
    }
    (destination / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return load_history(destination)


def load_history(directory):
    directory = Path(directory)
    manifest = json.loads((directory / "manifest.json").read_text())
    if not all(
        checksum(directory / name) == sha for name, sha in manifest["products"].items()
    ):
        raise ValueError("Baseline historical inputs failed integrity")
    with np.load(directory / "history.npz") as source:
        data = {name: source[name] for name in source.files}
    np.testing.assert_array_equal(data["months"], BASELINE_MONTHS)
    return {**data, "identity": manifest["identity"]}
