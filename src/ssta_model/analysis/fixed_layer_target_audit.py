"""Bounded V04-M native depth and target support diagnostics; no trajectories."""

import json
import shutil
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.fixed_layer_depth_audit import depth_comparison, slab_transfer
from ssta_model.analysis.modern_circulation import domains, quantiles, weighted_stats
from ssta_model.data.argo_fixed_layer import (
    aggregate_quadrature,
    apply_vertical,
    normalise_source,
    pressure_depth,
)
from ssta_model.data.argo_thermodynamics import (
    aligned_historical_sources,
    potential_temperature,
)
from ssta_model.data.era5_h_candidate import retain_baseline_poles
from ssta_model.data.mld_rebuild import bilinear_depth, source_fixed_depth
from ssta_model.data.model_inputs import fixed_depth
from ssta_model.data.prepare import checksum

ROOT = Path.cwd()
OUT = ROOT / "runs/scientific_analysis/v04m_fixed_layer_depth_audit/supplement_v2"


def save(name, value):
    with (OUT / name).open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    OUT.mkdir(exist_ok=False)
    save(
        "resources.json",
        {
            "free_bytes": shutil.disk_usage(ROOT).free,
            "estimated_output_bytes_max": 100000000,
            "estimated_RAM_bytes": 2000000000,
            "no_state_advancement": True,
        },
    )
    alternatives = []
    results = {}
    with xr.open_dataset(
        ROOT / "data/raw/mld_dr003_ref10m_v2023.nc", decode_times=False
    ) as raw:
        _, maximum, counts = source_fixed_depth(raw)
        save(
            "source.json",
            {
                "sha256": checksum(ROOT / "data/raw/mld_dr003_ref10m_v2023.nc"),
                "attributes": str(raw.attrs),
                "months": raw.time.values.tolist(),
                "variables": {k: str(v.attrs) for k, v in raw.variables.items()},
            },
        )
        for hemi in ["north", "south"]:
            with xr.open_dataset(ROOT / f"data/processed/{hemi}_surface.nc") as d:
                baseline = d.load()
            with xr.open_dataset(
                ROOT / f"data/processed/cnes_cls22_candidate/supplied_{hemi}_native.nc"
            ) as d:
                n = d.load()
            with xr.open_dataset(
                ROOT / f"data/processed/{hemi}_surface_h_era5_bilinear.nc"
            ) as d:
                bil = d.load()
            for key in ["latitude", "longitude"]:
                np.testing.assert_array_equal(n[key], baseline[key])
                np.testing.assert_array_equal(n[key], bil[key])
            reconstructed = fixed_depth(raw, baseline, n[["ocean"]])
            # Original preparation returns a Dataset containing H and donor metadata.
            print("fixed_depth return", type(reconstructed), flush=True)
            h0 = baseline.H.values
            h1 = n.H.values
            np.testing.assert_allclose(
                reconstructed.H, h0, rtol=0, atol=0, equal_nan=True
            )
            interp, _, _ = bilinear_depth(
                maximum,
                counts,
                raw.lat.values,
                raw.lon.values,
                n.latitude.values,
                n.longitude.values,
                n.ocean.values == 1,
            )
            interp, _ = retain_baseline_poles(
                interp,
                n.latitude.values,
                n.ocean.values == 1,
                h0,
                baseline.input_valid.values == 1,
            )
            np.testing.assert_allclose(interp, h1, rtol=0, atol=0, equal_nan=True)
            np.testing.assert_array_equal(bil.H, n.H)
            alternatives.append(h0.ravel())
            active = n.active.values == 1
            a = n.area.values
            groups = domains(n.latitude.values, n.longitude.values)
            speed = np.hypot(n.u_geo.values, n.v_geo.values)
            groups["high_current_original_upper_decile"] = (
                speed >= quantiles(speed[active], a[active], [0.9])[0]
            )
            groups["polar_retention"] = np.broadcast_to(
                abs(n.latitude.values[:, None]) > 89.5, active.shape
            )
            results[hemi] = {
                "alignment_and_original_preparation_exact": True,
                "groups": {},
            }
            for key, mask in groups.items():
                use = active & mask
                if not use.any():
                    continue
                row = depth_comparison(h1, h0, a, use)
                for g in row["groups"].values():
                    for wt, values in g.items():
                        for entry in values.values():
                            if "area_m2" in entry:
                                entry[
                                    "weight_sum_m3"
                                    if wt == "original_volume"
                                    else "weight_sum_m2"
                                ] = entry.pop("area_m2")
                row["slab_amplitude_relative_by_period_years"] = {
                    str(p): weighted_stats(
                        abs(slab_transfer(h0, 1 / (p * 365.25 * 86400)))
                        / abs(slab_transfer(h1, 1 / (p * 365.25 * 86400)))
                        - 1,
                        a,
                        use,
                    )
                    for p in [0.5, 1, 5, 10, 20]
                }
                row["thermal_inertia_difference_J_m2_K"] = weighted_stats(
                    1025 * 3990 * (h0 - h1), a, use
                )
                row["volume_difference_m3"] = float(np.nansum(a[use] * (h0 - h1)[use]))
                results[hemi]["groups"][key] = row
            print(hemi, "native complete", flush=True)
    save("native_preparation_and_comparison_v2.json", results)
    observation(alternatives)


def observation(alternatives):
    base = ROOT / "data/processed/argo_fixed_layer/argo_fixed_layer_temperature.nc"
    with xr.open_dataset(base) as d:
        original = d.load()
    with xr.open_dataset(
        ROOT
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/native_overlap_geometry.nc"
    ) as d:
        g = d.load()
    row = g.argo_cell.values
    h = g.native_H.values
    alt = np.empty_like(h)
    for i in [0, 1]:
        use = g.hemisphere.values == i
        alt[use] = alternatives[i][g.native_flat_index.values[use]]
    area = g.overlap_area.values
    total = original.latitude.size * original.longitude.size
    area_sum = np.bincount(row, weights=area, minlength=total)
    volumes = [np.bincount(row, weights=area * v, minlength=total) for v in [h, alt]]
    effective = [
        np.divide(v, area_sum, out=np.full(total, np.nan), where=area_sum > 0)
        for v in volumes
    ]
    common = original.common_support.values.ravel() == 1
    lat = np.repeat(original.latitude.values, original.longitude.size)
    lon = np.tile(original.longitude.values, original.latitude.size)
    front = (
        ((lat >= 30) & (lat <= 45) & (lon >= -80) & (lon < -40))
        | ((lat >= 25) & (lat <= 45) & (lon >= 125) & (lon < 170))
        | ((lat >= -65) & (lat <= -45))
    )
    selected = []
    for k in range(3):
        for f in [False, True]:
            ids = np.flatnonzero(
                common & (np.digitize(effective[0], [50, 150]) == k) & (front == f)
            )
            if len(ids):
                selected.append(int(ids[0]))
    save(
        "predeclared_sample_ids.json",
        {
            "ids": selected,
            "selection": "original effective-H classes crossed frontal boxes; minimum flattened ID; no outcome selection",
        },
    )
    with (
        xr.open_dataset(
            ROOT / "data/raw/RG_ArgoClim_Temperature_2019.nc", decode_times=False
        ) as rt,
        xr.open_dataset(
            ROOT / "data/raw/RG_ArgoClim_Salinity_2019.nc", decode_times=False
        ) as rs,
    ):
        aligned_historical_sources(rt, rs)
        t = normalise_source(rt)
        s = normalise_source(
            rs.rename(
                {
                    "ARGO_SALINITY_MEAN": "ARGO_TEMPERATURE_MEAN",
                    "ARGO_SALINITY_ANOMALY": "ARGO_TEMPERATURE_ANOMALY",
                }
            )
        )
        depth = np.repeat(
            pressure_depth(t.PRESSURE.values, original.latitude.values),
            original.longitude.size,
            axis=1,
        )
        weights = [aggregate_quadrature(row, area, v, depth) for v in [h, alt]]
        valid = [np.isfinite(w).all(axis=0) for w in weights]

        # Only support is accumulated for all footprints, no alternative target is built.
        def field(d, name, i=None):
            v = d[name]
            if i is not None:
                v = v.isel(TIME=i)
            return (
                v.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(len(t.PRESSURE), total)
            )

        tm = field(t, "ARGO_TEMPERATURE_MEAN")
        sm = field(s, "ARGO_TEMPERATURE_MEAN")
        sample_values = [[], []]
        for m in range(180):
            temp = tm + field(t, "ARGO_TEMPERATURE_ANOMALY", m)
            sal = sm + field(s, "ARGO_TEMPERATURE_ANOMALY", m)
            good = np.isfinite(temp) & np.isfinite(sal) & (sal >= 0)
            for k, w in enumerate(weights):
                valid[k] &= np.all(good | (w <= 0), axis=0)
            theta, _, _ = potential_temperature(
                temp[:, selected],
                sal[:, selected],
                t.PRESSURE.values[:, None],
                lon[selected],
                lat[selected],
            )
            for k, w in enumerate(weights):
                sample_values[k].append(apply_vertical(theta, w[:, selected]))
            if m % 30 == 0:
                print("profile support month", m, flush=True)
    paired = valid[0] & valid[1] & common
    report = {
        "original_common_cells": int(common.sum()),
        "lost_original_cells": int((common & ~valid[1]).sum()),
        "gained_outside_original_common": int(
            (~common & valid[1] & (area_sum > 0)).sum()
        ),
        "lost_area_m2": float(area_sum[common & ~valid[1]].sum()),
        "volume_original_m3": float(volumes[0][paired].sum()),
        "volume_alternative_m3": float(volumes[1][paired].sum()),
        "effective_H_transition_area_m2": [
            [
                float(
                    area_sum[
                        paired
                        & (np.digitize(effective[0], [50, 150]) == i)
                        & (np.digitize(effective[1], [50, 150]) == j)
                    ].sum()
                )
                for j in range(3)
            ]
            for i in range(3)
        ],
        "samples": [],
    }
    diff = np.array(sample_values[1]) - np.array(sample_values[0])
    for j, cell in enumerate(selected):
        delta = diff[:, j]
        anomaly = delta - delta.reshape(15, 12).mean(axis=0)[np.arange(180) % 12]
        report["samples"].append(
            {
                "cell": cell,
                "latitude": float(lat[cell]),
                "longitude": float(lon[cell]),
                "original_effective_H_m": float(effective[0][cell]),
                "alternative_effective_H_m": float(effective[1][cell]),
                "complete_both": bool(paired[cell]),
                "absolute_difference_mean_K": float(np.mean(delta)),
                "absolute_difference_rms_K": float(np.sqrt(np.mean(delta**2))),
                "anomaly_difference_rms_K": float(np.sqrt(np.mean(anomaly**2))),
            }
        )
    save("observation_target_feasibility.json", report)
    xr.Dataset(
        {
            "original_support": ("cell", valid[0].astype("i1")),
            "alternative_support": ("cell", valid[1].astype("i1")),
            "area": ("cell", area_sum),
            "original_effective_H": ("cell", effective[0]),
            "alternative_effective_H": ("cell", effective[1]),
        }
    ).to_netcdf(OUT / "target_support.nc")
