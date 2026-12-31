"""Prospective E3 and Annual24 extraction. No historical driver or display cache."""

import os
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.data.annual24 import PAIRS, AnnualForcing, load_pair
from ssta_model.data.original_sources import required_data_file
from ssta_model.data.preview import block_layout, projected_diffusion
from ssta_model.file_identity import bounded_path, digest
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange

# CNES-CLS22 native and E3 parent products authenticated by E02b, not viewer exports.
CNES = {
    "north": (
        "69f5de372968128037a23ef532c7532e68415fde698814372d114e2cc1a0556e",
        "251aab75721bcfb08cc919304bae5b3d8eaf16488cdd590ecc4324771b5a9596",
    ),
    "south": (
        "170224ab58364e77a76b72f05b2dc57a7ff34f2d8932f367691632fb8b708acc",
        "b2dfacf2a55b6eca6e0ab2f09b470d740848788f5b6003191dde7794919da8d3",
    ),
}


def absolute(root):
    root = Path(root)
    if (
        not root.is_absolute()
        or ".." in root.parts
        or any(p.is_symlink() for p in (root, *root.parents))
    ):
        raise ValueError("Expected an absolute non-symlink root")
    return root


def native_name(h):
    return f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"


def products(h):
    if h not in CNES:
        raise ValueError("Invalid hemisphere")
    folder = "data/processed/cnes_cls22_candidate"
    branch = "verified_offline" if h == "north" else "verified_analysis"
    analysis = "runs/scientific_analysis"
    return {
        native_name(h): CNES[h][0],
        f"{folder}/E3_{h}_coarse.nc": CNES[h][1],
        f"{analysis}/v03b_expanded_seasonal_forcing/{branch}/{h}_24_eofs.nc": PAIRS[h][
            0
        ],
        f"{analysis}/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc": PAIRS[
            h
        ][1],
    }


def verified_products(root, h, *, native_only=False):
    root = absolute(root)
    if "globetest" in Path(os.environ.get("SSTA_DATA_ROOT", "")).parts:
        raise ValueError("Retired sibling is not a data root")
    paths = {}
    for name, expected in products(h).items():
        if native_only and name != native_name(h):
            continue
        path = (
            required_data_file(root, name)
            if name.startswith("data/")
            else bounded_path(root, name)
        )
        if not path.is_file() or digest(path) != expected:
            raise ValueError(f"Unverified scientific product: {name}")
        paths[name] = path
    return paths


def extract(root, h, months, kernel, *, first_index=0):
    """Fixed late-winter H in m, area m², signed east/south flux m³/s."""
    paths = verified_products(root, h)
    native, parent, basis, _ = paths
    with xr.open_dataset(paths[native]) as ds:
        fine = {
            k: ds[k].values
            for k in ("area", "H", "latitude", "longitude", "active", "ocean")
        }
    for k in ("active", "ocean"):
        fine[k] = fine[k].astype(bool)
    mapping, lat, lon, _ = block_layout(fine["latitude"], fine["longitude"], 2)
    with xr.open_dataset(paths[parent]) as ds:
        d = {
            k: ds[k].values
            for k in (
                "area",
                "H",
                "latitude",
                "longitude",
                "active",
                "core",
                "east",
                "south",
            )
        }
        for k in ("active", "core"):
            d[k] = d[k].astype(bool)
        if not (
            np.array_equal(lat, d["latitude"])
            and np.array_equal(lon, d["longitude"])
            and np.array_equal(
                d["core"],
                ds.all_child_faces.values.astype(bool)
                & ds.known_outer_faces.values.astype(bool)
                & d["active"],
            )
        ):
            raise ValueError("Parent coordinates or E3 eligibility differ")
        grid = MaskedMUSCL(
            d["area"] * d["H"],
            d["core"],
            d["east"],
            d["south"],
            connectivity=WetFaces(fine["ocean"], mapping),
            kernel=kernel,
        )
        exchange = paired_exchange(grid, d["area"], d["H"])
        for k in (
            "supported",
            "divergence_m3_s",
            "lambda",
            "up_m3_s",
            "down_m3_s",
            "S_u",
        ):
            if not np.array_equal(exchange[k], ds[k].values, equal_nan=True):
                raise ValueError(f"Incorrect paired exchange: {k}")
    geometry = projected_diffusion(fine, dict(d, mapping=mapping), 1.0)
    pcs, t, e = load_pair(root, h, basis, months)
    if not np.array_equal(np.isfinite(t[0]), d["active"]):
        raise ValueError("Annual24 support mismatch")
    forcing = AnnualForcing(
        pcs,
        t,
        e,
        dict(
            hemisphere=h,
            basis_sha256=PAIRS[h][0],
            runtime_sha256=PAIRS[h][1],
            historical_months=months.astype(str).tolist(),
        ),
        first_index=first_index,
    )
    return dict(
        data=d,
        geometry=geometry,
        grid=grid,
        exchange=exchange,
        circulation_selection=dict(
            source="cnes_cls22_supplied", support="e3_complete_known_faces"
        ),
    ), forcing
