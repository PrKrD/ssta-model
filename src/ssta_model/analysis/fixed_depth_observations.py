"""Rebuild both O01-T targets on the same native overlaps and complete calendars."""

import numpy as np
import xarray as xr
from scipy.sparse import coo_matrix, save_npz

from ssta_model.argo_observations import write_dataset
from ssta_model.argo_potential_temperature import SOURCE_S, SOURCE_T
from ssta_model.data.argo_fixed_layer import (
    aggregate_quadrature,
    apply_vertical,
    climatology,
    monthly_coordinates,
    normalise_source,
    pressure_depth,
    supported_depth,
)
from ssta_model.data.argo_thermodynamics import (
    aligned_historical_sources,
    potential_temperature,
)

O01 = "runs/scientific_analysis/o01_argo_fixed_layer_observations"
BASE = "data/processed/argo_fixed_layer"
ORIGINAL = BASE + "/potential_temperature/argo_fixed_layer_potential_temperature.nc"


def prepare_target(root, out, depths):
    """Use bounded monthly slabs and exact original O01-T qualification checks."""
    with (
        xr.open_dataset(root / SOURCE_T, decode_times=False) as raw_t,
        xr.open_dataset(root / SOURCE_S, decode_times=False) as raw_s,
        xr.open_dataset(root / BASE / "argo_fixed_layer_temperature.nc") as o01,
        xr.open_dataset(root / ORIGINAL) as o01t,
        xr.open_dataset(root / O01 / "native_overlap_geometry.nc") as overlap,
    ):
        aligned_historical_sources(raw_t, raw_s)
        t = normalise_source(raw_t)
        s = raw_s.sel(LATITUDE=t.LATITUDE, PRESSURE=t.PRESSURE)
        s = s.assign_coords(
            LONGITUDE=(s.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby("LONGITUDE")
        month, time, bounds = monthly_coordinates(raw_t.TIME)
        np.testing.assert_array_equal(time.astype("datetime64[ns]"), o01t.time)
        np.testing.assert_array_equal(bounds.astype("datetime64[ns]"), o01t.time_bounds)
        lat, lon = t.LATITUDE.values, t.LONGITUDE.values
        assert len(time) == 180
        for d in (o01, o01t):
            np.testing.assert_array_equal(lat, d.latitude)
            np.testing.assert_array_equal(lon, d.longitude)
        n = len(lat) * len(lon)
        latitude, longitude = np.repeat(lat, len(lon)), np.tile(lon, len(lat))
        z = np.repeat(pressure_depth(t.PRESSURE.values, lat), len(lon), axis=1)
        rows = overlap.argo_cell.values
        areas = overlap.overlap_area.values
        area = np.bincount(rows, weights=areas, minlength=n)
        orig_h = overlap.native_H.values
        alt_h = np.empty_like(orig_h)
        for i, h in enumerate(("north", "south")):
            use = overlap.hemisphere.values == i
            alt_h[use] = depths[h].ravel()[overlap.native_flat_index.values[use]]
        depths_by_target = [orig_h, alt_h]
        volumes = [
            np.bincount(rows, weights=areas * hh, minlength=n)
            for hh in depths_by_target
        ]
        maxima = np.zeros((2, n))
        for maximum, hh in zip(maxima, depths_by_target):
            np.maximum.at(maximum, rows, hh)
        weights = [aggregate_quadrature(rows, areas, hh, z) for hh in depths_by_target]
        union = (weights[0] > 0) | (weights[1] > 0)
        level, cell = np.nonzero(union)
        p = t.PRESSURE.values
        shape = (len(p), n)

        def profile(dataset, name, i=None):
            field = dataset[name]
            if i is not None:
                field = field.isel(TIME=i)
            return (
                field.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(shape)
            )

        tm = profile(t, "ARGO_TEMPERATURE_MEAN")
        sm = profile(s, "ARGO_SALINITY_MEAN")
        potential = np.full((2, len(time), n), np.nan)
        insitu = np.full_like(potential, np.nan)
        source_support = np.repeat((area > 0)[None, :], 2, axis=0)
        invalid = np.zeros(2, dtype=int)
        for i in range(len(time)):
            ta = profile(t, "ARGO_TEMPERATURE_ANOMALY", i)
            sa = profile(s, "ARGO_SALINITY_ANOMALY", i)
            source_support &= np.isfinite(ta[0]) & (
                supported_depth(ta, z)[None, :] >= maxima
            )
            temp = tm + ta
            sal = sm + sa
            theta, _, valid = potential_temperature(
                temp[level, cell],
                sal[level, cell],
                p[level],
                longitude[cell],
                latitude[cell],
            )
            converted = np.full(shape, np.nan)
            converted[level, cell] = theta
            for j, w in enumerate(weights):
                potential[j, i] = apply_vertical(converted, w)
                insitu[j, i] = apply_vertical(temp, w)
                invalid[j] += np.count_nonzero(
                    (w[level, cell] > 0) & (~valid | ~np.isfinite(theta))
                )
            if i % 12 == 11:
                print("V04-N observation:", str(month[i]), flush=True)
        np.testing.assert_array_equal(
            source_support[0], o01.common_support.values.ravel() == 1
        )
        joint = (
            source_support
            & np.isfinite(potential).all(axis=1)
            & np.isfinite(insitu).all(axis=1)
        )
        np.testing.assert_array_equal(joint[0], o01t.joint_support.values.ravel() == 1)
        reference = np.ones(len(time), bool)
        anomaly = np.array(
            [
                climatology(np.where(mask, values, np.nan), month, reference, 15)[2]
                for mask, values in zip(joint, potential)
            ]
        )
        original = o01t.theta_prime_candidate.values.reshape(len(time), n)
        np.testing.assert_allclose(
            anomaly[0], original, rtol=0, atol=2e-12, equal_nan=True
        )
        original_error = float(np.nanmax(abs(anomaly[0] - original)))
        for j in range(2):
            for m in range(12):
                assert (
                    np.max(
                        abs(
                            anomaly[j, month.astype(int) % 12 == m][:, joint[j]].mean(
                                axis=0
                            )
                        )
                    )
                    < 2e-12
                )
        o02 = (
            root
            / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
        )
        with xr.open_dataset(o02) as o02_data:
            o02_cells = o02_data.cell.values
        assert joint[0, o02_cells].all()
        pair = o02_cells[joint[1, o02_cells]]
        nx = 141 * 720
        columns = overlap.computational_flat_index.values
        assert np.all((columns >= 0) & (columns < 2 * nx))
        w_alt = areas * alt_h / volumes[1][rows]
        matrix = coo_matrix((w_alt, (rows, columns)), shape=(n, 2 * nx)).tocsr()
        np.testing.assert_allclose(
            np.asarray(matrix.sum(axis=1)).ravel()[area > 0], 1, atol=2e-13, rtol=0
        )
        save_npz(out / "overlap_weights.npz", matrix)
        spatial = ("representation", "latitude", "longitude")
        dims = (len(lat), len(lon))
        effective = np.divide(
            volumes, area, out=np.full((2, n), np.nan), where=area > 0
        )
        qualified_theta = np.where(joint[:, None, :], potential, np.nan)
        ds = xr.Dataset(
            {
                "potential_temperature_anomaly": (
                    ("representation", "time", "latitude", "longitude"),
                    anomaly.reshape(2, len(time), *dims),
                    {"units": "K"},
                ),
                "potential_temperature": (
                    ("representation", "time", "latitude", "longitude"),
                    qualified_theta.reshape(2, len(time), *dims),
                    {"units": "degree_Celsius"},
                ),
                "joint_support": (spatial, joint.reshape(2, *dims).astype("i1")),
                "O01_source_support": (
                    spatial,
                    source_support.reshape(2, *dims).astype("i1"),
                ),
                "H_effective": (spatial, effective.reshape(2, *dims), {"units": "m"}),
                "overlap_volume": (
                    spatial,
                    np.asarray(volumes).reshape(2, *dims),
                    {"units": "m3"},
                ),
                "paired_cell": ("paired", pair),
            },
            coords={
                "representation": ["bilinear", "containing"],
                "time": time,
                "latitude": lat,
                "longitude": lon,
            },
            attrs={
                "support": "O01 native complete coverage, followed by O01-T valid T/SP and no GSW failures on required levels; paired metrics restricted to existing O02 rows"
            },
        )
        write_dataset(ds, out / "target.nc")
        return {
            "months": len(time),
            "O01_counts": source_support.sum(axis=1).tolist(),
            "O01T_counts": joint.sum(axis=1).tolist(),
            "O02_original_cells": len(o02_cells),
            "paired_O02_cells": len(pair),
            "alternative_losses_vs_original_joint": int((joint[0] & ~joint[1]).sum()),
            "alternative_gains_vs_original_joint": int((joint[1] & ~joint[0]).sum()),
            "invalid_required_thermodynamic_samples": invalid.tolist(),
            "original_theta_prime_max_abs_error_K": original_error,
        }
