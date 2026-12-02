"""Read-only V02-R native-H overlap geometry for a mapped Argo profile."""

import json

import numpy as np
import xarray as xr
from scipy.sparse import coo_matrix, save_npz

from ssta_model.data.argo_fixed_layer import spherical_overlaps
from ssta_model.data.model_inputs import spherical_cell_areas
from ssta_model.data.prepare import checksum

V02R = "runs/scientific_analysis/v02r_fixed_layer_baseline"


def build_geometry(root, latitude, longitude, destination):
    """Verify native sums against frozen V02-R volumes before any observation use."""
    provenance = json.loads(
        (
            root / "runs/scientific_analysis/s01_transport_tendencies/provenance.json"
        ).read_text()
    )
    cache = root / "runs/application_cache/preview" / provenance["cache_identity"]
    records = {}

    def record(path):
        records[str(path.relative_to(root))] = checksum(path)

    with xr.open_dataset(root / "data/processed/era5_ocean_mask.nc") as d:
        areas = spherical_cell_areas(d).load()
    record(root / "data/processed/era5_ocean_mask.nc")
    rows, indices, overlaps, Hs, parents, hemispheres, e3s = ([] for _ in range(7))
    n = len(latitude) * len(longitude)
    native_summary = {}
    offset = 0
    original_area = 0.0
    for hemisphere, h in enumerate(["north", "south"]):
        hp = root / f"data/processed/{h}_surface_h_era5_bilinear.nc"
        cp = root / "data/processed/mean_circulation_era5_1979_2025.nc"
        gp = root / V02R / f"{h}_geometry_initial.nc"
        for path in [hp, cp, gp, cache / f"{h}.npz"]:
            record(path)
        with xr.open_dataset(hp) as d:
            H = d.H.values.copy()
            lat = d.latitude.values
            lon = d.longitude.values
            attrs = dict(d.attrs)
        with xr.open_dataset(cp) as d:
            c = d.sel(latitude=lat)
            np.testing.assert_array_equal(c.H.values, H)
            active = c.model_active.values == 1
        with xr.open_dataset(gp) as d:
            g = d.load()
        with np.load(cache / f"{h}.npz") as d:
            mapping = d["native_mapping"].copy()
        a = areas.sel(latitude=lat).values
        coarse_a = np.bincount(
            mapping[active], weights=a[active], minlength=g.area.size
        ).reshape(g.area.shape)
        coarse_v = np.bincount(
            mapping[active], weights=(a[active] * H[active]), minlength=g.area.size
        ).reshape(g.area.shape)
        np.testing.assert_allclose(coarse_a, g.area.values, rtol=2e-14, atol=1e-3)
        coarse_active = g.active.values == 1
        np.testing.assert_array_equal(coarse_a > 0, coarse_active)
        assert np.all(coarse_v[~coarse_active] == 0)
        assert np.isnan(g.volume.values[~coarse_active]).all()
        np.testing.assert_allclose(
            coarse_v[coarse_active], g.volume.values[coarse_active], rtol=2e-14, atol=1
        )
        np.testing.assert_allclose(
            coarse_v[g.active.values == 1] / coarse_a[g.active.values == 1],
            g.H.values[g.active.values == 1],
            rtol=2e-14,
        )
        assert np.all(np.isfinite(H[active]) & (H[active] > 0))
        r, i, a_overlap = spherical_overlaps(lat, lon, a, active, latitude, longitude)
        rows.append(r)
        indices.append(i)
        overlaps.append(a_overlap)
        Hs.append(H.ravel()[i])
        parents.append(mapping.ravel()[i] + offset)
        hemispheres.append(np.full(len(i), hemisphere))
        e3s.append(g.core.values.ravel()[mapping.ravel()[i]] == 1)
        original_area += a[active].sum()
        native_summary[h] = {
            "active_cells": int(active.sum()),
            "active_area_m2": float(a[active].sum()),
            "H_min_m": float(H[active].min()),
            "H_max_m": float(H[active].max()),
            "H_provenance": attrs,
            "coarse_shape": list(g.area.shape),
            "coarse_flat_offset": offset,
            "missing_H_on_original_active_area_m2": 0.0,
        }
        offset += g.area.size
    row, index, area, H, parent, hemisphere, e3 = [
        np.concatenate(x)
        for x in [rows, indices, overlaps, Hs, parents, hemispheres, e3s]
    ]
    total = np.bincount(row, weights=area, minlength=n)
    volume = np.bincount(row, weights=area * H, minlength=n)
    effective = np.full(n, np.nan)
    np.divide(volume, total, out=effective, where=total > 0)
    deviation = np.full(n, np.nan)
    np.divide(
        np.bincount(row, weights=area * (H - effective[row]) ** 2, minlength=n),
        total,
        out=deviation,
        where=total > 0,
    )
    maxH = np.zeros(n)
    np.maximum.at(maxH, row, H)
    minH = np.full(n, np.inf)
    np.minimum.at(minH, row, H)
    weights = coo_matrix((area * H, (row, parent)), shape=(n, offset)).tocsr()
    save_npz(destination / "model_volume_weights.npz", weights)
    xr.Dataset(
        {
            "argo_cell": ("contribution", row.astype("i4")),
            "hemisphere": ("contribution", hemisphere.astype("i1")),
            "native_flat_index": ("contribution", index.astype("i4")),
            "computational_flat_index": ("contribution", parent.astype("i4")),
            "overlap_area": ("contribution", area, {"units": "m2"}),
            "native_H": ("contribution", H, {"units": "m"}),
            "overlap_volume": ("contribution", area * H, {"units": "m3"}),
            "E3_supported": ("contribution", e3.astype("i1")),
        },
        attrs={
            "model_computational_order": "North flattened row-major, then South; offsets/shapes in geometry_verification.json",
            "assumption": "Mapped Argo profile is horizontally uniform within each one-degree footprint. Preserve every overlapping native H and actual physical overlap volume; no subgrid observational structure inferred.",
        },
    ).to_netcdf(
        destination / "native_overlap_geometry.nc",
        encoding={
            k: {"zlib": True, "complevel": 4}
            for k in [
                "argo_cell",
                "hemisphere",
                "native_flat_index",
                "computational_flat_index",
                "overlap_area",
                "native_H",
                "overlap_volume",
                "E3_supported",
            ]
        },
    )
    argo_grid = xr.Dataset(coords={"latitude": latitude, "longitude": longitude})
    footprint = spherical_cell_areas(argo_grid).values.ravel()
    return {
        "row": row,
        "H": H,
        "area": area,
        "parent": parent,
        "total_area": total,
        "volume": volume,
        "H_effective": effective,
        "H_spread": np.sqrt(deviation),
        "H_min": np.where(np.isfinite(minH), minH, np.nan),
        "H_max": np.where(total > 0, maxH, np.nan),
        "E3_area": np.bincount(row, weights=area * e3, minlength=n),
        "equivalent_native_cells": np.bincount(
            row, weights=np.ones(len(row)), minlength=n
        ),
        "footprint_area": footprint,
        "native": native_summary,
        "original_active_area": float(original_area),
        "source_hashes": records,
    }
