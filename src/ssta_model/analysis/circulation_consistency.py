"""Offline fixed-layer exchange identities, coastal faces and graph diagnostics."""

import numpy as np
import xarray as xr

from ssta_model.analysis.modern_circulation import (
    boundary_distance,
    weighted_stats,
)
from ssta_model.analysis.transport_coverage import periodic_labels, wet_face_lengths
from ssta_model.data.preview import block_layout
from ssta_model.physics.masked_advection import (
    MaskedMUSCL,
    neighbours,
    supported_geometry,
)
from ssta_model.physics.paired_exchange import temperature_forms

RADIUS = 6371000.0
AREA_RADIUS = 6371229.0
DAY = 86400.0
TERMS = ["velocity_H", "H_remainder", "Ekman"]


def arrays(ds):
    return {k: v.values for k, v in ds.variables.items()}


def divergence(east, south):
    """Outward sum of one shared east/south flux; unknown stays NaN."""
    north = np.r_[np.full_like(south[:1], np.nan), south[:-1]]
    return east - np.roll(east, 1, 1) + south - north


def wet_lengths(latitude, nx):
    east = np.broadcast_to(
        np.full((len(latitude), 1), RADIUS * np.deg2rad(360 / nx)), (len(latitude), nx)
    )
    south = east.copy() * np.cos(np.deg2rad(latitude[:, None] - (360 / nx) / 2))
    return east, south


def exact_native(data, ek_u, ek_v):
    """Principal shared-face decomposition and independent H-remainder identity."""
    lat, area, H = data["latitude"], data["area"], data["H"]
    ocean, active = data["ocean"] == 1, data["active"] == 1

    def faces(depth, u, v):
        return supported_geometry(lat, area, depth, u, v, ocean, active)

    geo = faces(H, data["u_geo"], data["v_geo"])
    vel = faces(np.ones_like(H), data["u_geo"], data["v_geo"])
    ek = faces(H, ek_u, ek_v)
    dv = divergence(vel["east"], vel["south"])
    dg, de = divergence(geo["east"], geo["south"]), divergence(ek["east"], ek["south"])
    use = data["supported"] == 1
    total = data["divergence_m3_s"]
    hterm = dg - H * dv
    # Independent neighbour expression for sum 0.5*(H_j-H_i)*v_n,j*L.
    # Land contributes exactly zero to both actual geo and velocity-only faces.
    le, ls = wet_lengths(lat, len(data["longitude"]))
    east = 0.5 * (np.roll(H, -1, 1) - H) * np.roll(data["u_geo"], -1, 1) * le
    west = -0.5 * (np.roll(H, 1, 1) - H) * np.roll(data["u_geo"], 1, 1) * le
    south = np.full_like(H, np.nan)
    north = south.copy()
    south[:-1] = -0.5 * (H[1:] - H[:-1]) * data["v_geo"][1:] * ls[:-1]
    north[1:] = 0.5 * (H[:-1] - H[1:]) * data["v_geo"][:-1] * ls[:-1]
    adjacent = neighbours(ocean, False)
    for term, wet in zip([west, east, north, south], adjacent):
        term[~wet] = 0
    independent = east + west + north + south
    np.testing.assert_allclose(hterm[use], independent[use], rtol=1e-9, atol=1e-7)
    np.testing.assert_allclose((dg + de)[use], total[use], rtol=1e-9, atol=1e-7)
    phi = np.deg2rad(lat)[:, None]
    # Analytic spherical divergence, adjusted for the retained area/face-radius
    # convention so that the comparison uses the same represented area.
    expected = (
        -(np.cos(phi) / (RADIUS * np.sin(phi)))
        * data["v_geo"]
        * (RADIUS / AREA_RADIUS) ** 2
    )
    result = {
        "D_velocity_H": H * dv,
        "D_H_remainder": hterm,
        "D_Ekman": de,
        "D_total": total.copy(),
        "div_velocity": dv / area,
        "beta_expectation": expected,
        "beta_residual": dv / area - expected,
        "independent_H_remainder": independent,
    }
    for key, value in list(result.items()):
        result[key] = np.where(use, value, np.nan)
    for term in TERMS + ["total"]:
        result["S_" + term] = -result["D_" + term] / area
    return result, {
        "maximum_D_sum_residual_m3_s": float(abs((dg + de - total)[use]).max()),
        "maximum_independent_H_remainder_residual_m3_s": float(
            abs((hterm - independent)[use]).max()
        ),
    }


def aggregate_terms(native, coarse, fields):
    mapping, lat, lon, _ = block_layout(native["latitude"], native["longitude"], 2)
    np.testing.assert_array_equal(lat, coarse["latitude"])
    np.testing.assert_array_equal(lon, coarse["longitude"])
    complete = (coarse["all_child_faces"] == 1) & (coarse["known_outer_faces"] == 1)
    use = (native["active"] == 1) & np.isfinite(fields["D_total"])
    result = {}
    for term in TERMS + ["total"]:
        sums = np.bincount(
            mapping[use],
            weights=fields["D_" + term][use],
            minlength=coarse["active"].size,
        ).reshape(coarse["active"].shape)
        result["D_" + term] = np.where(complete, sums, np.nan)
        result["S_" + term] = -result["D_" + term] / coarse["area"]
    actual = divergence(coarse["east"], coarse["south"])
    residual = result["D_total"][complete] - actual[complete]
    np.testing.assert_allclose(residual, 0, atol=1e-7, rtol=0)
    gross_up = np.bincount(
        mapping[use],
        weights=np.maximum(fields["D_total"][use], 0),
        minlength=coarse["active"].size,
    ).reshape(coarse["active"].shape)
    gross_down = np.bincount(
        mapping[use],
        weights=np.maximum(-fields["D_total"][use], 0),
        minlength=coarse["active"].size,
    ).reshape(coarse["active"].shape)
    result["native_gross_up"] = np.where(complete, gross_up, np.nan)
    result["native_gross_down"] = np.where(complete, gross_down, np.nan)
    result["coarse_net_up"] = np.maximum(result["D_total"], 0)
    result["coarse_net_down"] = np.maximum(-result["D_total"], 0)
    result["cancelled_up_down"] = result["native_gross_up"] - result["coarse_net_up"]
    np.testing.assert_allclose(
        result["cancelled_up_down"][complete],
        (result["native_gross_down"] - result["coarse_net_down"])[complete],
        rtol=1e-8,
        atol=1e-7,
    )
    return result, float(abs(residual).max())


def decomposition_statistics(fields, area, use):
    use = use & np.isfinite(fields["S_total"])
    if not use.any():
        return {"cells": 0}
    values = np.stack([fields["S_" + t][use] for t in TERMS], axis=1)
    w = area[use]
    w = w / w.sum()
    means = np.sum(w[:, None] * values, axis=0)
    second = np.einsum("i,ij,ik->jk", w, values, values)
    covariance = second - np.outer(means, means)
    result = {
        "cells": int(use.sum()),
        "area_m2": float(area[use].sum()),
        "second_moment_matrix_m2_s2": second.tolist(),
        "covariance_matrix_m2_s2": covariance.tolist(),
        "term_order": TERMS,
    }
    for key in TERMS + ["total"]:
        f = fields["S_" + key]
        stats = weighted_stats(f, area, use)
        stats["mean_absolute_m_s"] = float(np.average(abs(f[use]), weights=area[use]))
        result[key] = stats
    result["sum_component_second_moments"] = float(np.trace(second))
    result["cross_second_moment_contribution"] = float(second.sum() - np.trace(second))
    result["total_second_moment"] = float(second.sum())
    result["absolute_cancellation_fraction"] = float(
        1
        - np.sum(area[use] * abs(fields["S_total"][use]))
        / np.sum(area[use] * np.sum(abs(values), axis=1))
    )
    np.testing.assert_allclose(
        second.sum(), result["total"]["rms"] ** 2, rtol=1e-9, atol=1e-20
    )
    return result


def safe_interior(data, rings=4, max_lat=80):
    safe = (data["vector"] == 1) & (data["active"] == 1)
    for _ in range(rings):
        safe &= np.logical_and.reduce(neighbours(safe, False))
    return safe & (abs(data["latitude"][:, None]) < max_lat)


def face_midpoints(data, axis):
    lat, lon = data["latitude"], data["longitude"]
    if axis == "east":
        yy = np.broadcast_to(lat[:, None], data["active"].shape)
        xx = np.broadcast_to((lon + (lon[1] - lon[0]) / 2)[None, :], yy.shape)
    else:
        yy = np.broadcast_to(
            ((lat[:-1] + lat[1:]) / 2)[:, None], data["active"][:-1].shape
        )
        xx = np.broadcast_to(lon[None, :], yy.shape)
    return yy, xx


def coastline_distance(data):
    ocean = data["ocean"] == 1 if "ocean" in data else data["ocean_fraction"] > 0
    ys, xs = [], []
    for axis, mask in [
        ("east", ocean != np.roll(ocean, -1, 1)),
        ("south", ocean[:-1] != ocean[1:]),
    ]:
        yy, xx = face_midpoints(data, axis)
        ys.extend(yy[mask])
        xs.extend(xx[mask])
    return boundary_distance(
        data["latitude"],
        data["longitude"],
        data["active"] == 1,
        np.asarray(ys),
        np.asarray(xs),
    )


def coast_fields(data):
    ocean = data["ocean"] == 1
    land = [~v for v in neighbours(ocean, True)]
    # True exterior is not coastline: neighbours() exterior=True ensures not land.
    bit = sum((1 << i) * mask.astype("i1") for i, mask in enumerate(land))
    H = data["H"]
    u = data["u_geo"]
    v = data["v_geo"]
    le, ls = wet_lengths(data["latitude"], len(data["longitude"]))
    ln = np.r_[ls[:1], ls[:-1]]
    normals = [-u * le, u * le, v * ln, -v * ls]
    indicator = sum(
        np.where(mask, H * normal, 0) for mask, normal in zip(land, normals)
    )
    east, south = data["east"], data["south"]
    north = np.r_[np.full_like(south[:1], np.nan), south[:-1]]
    outward = np.stack([east, -np.roll(east, 1, 1), south, -north])
    return {
        "land_orientation_bits": np.where(data["active"] == 1, bit, 0),
        "land_normal_indicator": np.where(data["supported"] == 1, indicator, np.nan),
        "wet_inflow": np.sum(np.maximum(-outward, 0), axis=0),
        "wet_outflow": np.sum(np.maximum(outward, 0), axis=0),
    }


def short_timescales(data, coast_distance, thresholds):
    core = data["core"] == 1
    area = data["area"]
    volume = area * data["H"]
    lam = data["lambda"]
    tau = np.full(lam.shape, np.nan)
    np.divide(1 / DAY, lam, out=tau, where=lam > 0)
    rows = []
    maps = {}
    for days in thresholds:
        use = core & (tau < days)
        labels = periodic_labels(use)
        maps[f"short_{days}_days_patch"] = labels
        patch_area = np.bincount(labels.ravel(), weights=np.where(use, area, 0).ravel())
        patch_cells = np.bincount(labels.ravel())
        row = {
            "threshold_days": days,
            "cells": int(use.sum()),
            "area_m2": float(area[use].sum()),
            "percent_eligible_area": float(100 * area[use].sum() / area[core].sum()),
            "volume_m3": float(volume[use].sum()),
            "up_Sv": float(data["up_m3_s"][use].sum() / 1e6),
            "fraction_total_upward": float(
                data["up_m3_s"][use].sum() / data["up_m3_s"][core].sum()
            ),
            "connected_patches": int(labels.max()),
            "largest_patch_area_m2": float(patch_area[1:].max())
            if len(patch_area) > 1
            else 0,
            "largest_patch_cells": int(patch_cells[1:].max())
            if len(patch_cells) > 1
            else 0,
        }
        for name, dist in [
            ("coast", coast_distance),
            ("artificial_open", data["distance_to_open_face_km"]),
        ]:
            row[name + "_distance_km"] = weighted_stats(dist, area, use)
        row["top_patch_areas_m2"] = sorted(patch_area[1:].tolist(), reverse=True)[:10]
        rows.append(row)
    return rows, maps


def topology(data):
    ocean = data["ocean_fraction"] > 0
    core = data["core"] == 1
    result = {}
    for axis, flux, a, b, o, p in [
        (
            "east",
            data["east"],
            core,
            np.roll(core, -1, 1),
            ocean,
            np.roll(ocean, -1, 1),
        ),
        ("south", data["south"][:-1], core[:-1], core[1:], ocean[:-1], ocean[1:]),
    ]:
        code = np.zeros(flux.shape, "i1")  # known but unapplied ocean
        code[~np.isfinite(flux)] = 3
        code[o != p] = 2  # represented coastline, actual known zero
        code[(flux != 0) & np.isfinite(flux) & a & b] = 1
        code[(flux != 0) & np.isfinite(flux) & (a != b)] = 4
        result[axis] = code
    return result


def boundary_transitions(old, new, native):
    oldcodes, newcodes = topology(old), topology(new)
    native = {**native, "ocean": native["ocean"] == 1}
    mapping, _, _, _ = block_layout(native["latitude"], native["longitude"], 2)
    lengths = wet_face_lengths(native, {**new, "native_mapping": mapping})
    maps = {}
    rows = []
    for axis, length in zip(["east", "south"], lengths):
        a, b = oldcodes[axis], newcodes[axis]
        length = length if axis == "east" else length[:-1]
        fa = old[axis] if axis == "east" else old[axis][:-1]
        fb = new[axis] if axis == "east" else new[axis][:-1]
        usecases = {
            "open_to_internal": (a == 4) & (b == 1),
            "known_unapplied_to_internal": (a == 0) & (b == 1),
            "unknown_to_internal": (a == 3) & (b == 1),
            "internal_to_open": (a == 1) & (b == 4),
            "known_unapplied_to_open": (a == 0) & (b == 4),
            "unknown_to_open": (a == 3) & (b == 4),
        }
        for label, use in usecases.items():
            key = axis + "_" + label
            maps[key] = use.astype("i1")
            row = {
                "axis": axis,
                "transition": label,
                "faces": int(use.sum()),
                "wet_length_km": float(length[use].sum() / 1000),
                "new_absolute_Sv": float(abs(fb[use]).sum() / 1e6),
                "new_signed_axis_Sv": float(fb[use].sum() / 1e6),
                "old_known_faces": int(np.isfinite(fa[use]).sum()),
                "old_known_absolute_Sv": float(
                    abs(fa[use & np.isfinite(fa)]).sum() / 1e6
                ),
            }
            rows.append(row)
    return maps, rows


def graph_audit(data):
    core = data["core"] == 1
    grid = MaskedMUSCL(
        data["area"] * data["H"],
        core,
        data["east"],
        data["south"],
        connectivity=data["connectivity"],
    )
    n = len(grid.active)
    zero = np.zeros(n)
    g = np.zeros(grid.open.sum())
    rate, _ = grid.rhs(zero, (g,))
    np.testing.assert_array_equal(rate, 0)
    const = np.full(n, 0.75)
    boundary = np.full(grid.open.sum(), 0.75)
    rate, _ = grid.rhs(const, (boundary,))
    np.testing.assert_array_equal(rate, 0)
    q = grid.reconstructed_faces(const, (boundary,))
    a, b = temperature_forms(grid, const, q, 0.75)
    np.testing.assert_allclose(a, b, atol=1e-9, rtol=1e-12)
    # At the actual zero subsurface anomaly, a nonzero constant must relax.
    a0, b0 = temperature_forms(grid, const, q, 0)
    expected = -np.maximum(grid.divergence, 0) * const
    np.testing.assert_allclose(a0, expected, rtol=1e-10, atol=1e-7)
    # One bounded instantaneous synthetic tracer, never integrated.
    tracer = np.sin(grid.active * 0.013)
    q = grid.reconstructed_faces(tracer, (g,))
    a, b = temperature_forms(grid, tracer, q, 0)
    scale = max(float(abs(a).sum()), 1)
    assert float(abs(a - b).sum()) / scale < 1e-12
    internal = ~grid.open
    flux = grid.flux[internal] * q[internal]
    assembled = np.bincount(
        grid.left[internal], weights=flux, minlength=n
    ) - np.bincount(grid.right[internal], weights=flux, minlength=n)
    cancellation = float(assembled.sum())
    assert abs(cancellation) / max(float(abs(flux).sum()), 1) < 1e-12
    expected_heat = -float((grid.outward * q[grid.open]).sum()) - float(
        (np.maximum(-grid.divergence, 0) * tracer).sum()
    )
    assert abs(a.sum() - expected_heat) / scale < 1e-12
    report = {
        "cells": n,
        "internal_nonzero_faces": int(internal.sum()),
        "open_nonzero_faces": int(grid.open.sum()),
        "no_x_slope_cells": int((~grid.slope_x).sum()),
        "no_y_slope_cells": int((~grid.slope_y).sum()),
        "no_both_slopes_cells": int((~grid.slope_x & ~grid.slope_y).sum()),
        "internal_flux_cancellation_K_m3_s": cancellation,
        "combined_heat_ledger_residual_K_m3_s": float(a.sum() - expected_heat),
        "zero_and_matching_constant_exact": True,
        "constant_zero_subsurface_relaxes_as_expected": True,
        "maximum_absolute_face_rate_s_1": float(grid.absolute_rate.max()),
        "maximum_cfl_substeps_per_1_5_day_A_stage": int(
            np.ceil(1.5 * DAY * grid.absolute_rate.max() / 0.25)
        ),
    }
    return grid, report


def numerical_fields(data, grid, diffusion_diagonal):
    core = data["core"] == 1
    lam = np.where(core, data["lambda"], 0)
    z = 3 * DAY * lam
    amp = (1 - z / 2) / (1 + z / 2)
    cfl = np.full(core.shape, np.nan)
    cfl.ravel()[grid.active] = grid.absolute_rate
    damping = 16.072239642825945 / (1025 * 3990 * data["H"])
    return {
        "dt_lambda": np.where(core, z, np.nan),
        "scalar_CN_amplification": np.where(core, amp, np.nan),
        "A_half_CFL_substeps_local": np.where(
            core, np.ceil(1.5 * DAY * cfl / 0.25), np.nan
        ),
        "B_diffusion_plus_relaxation_diagonal_dt": 3
        * DAY
        * (diffusion_diagonal + lam + damping),
    }


def write_maps(path, data, fields, attrs=None):
    if path.exists():
        raise FileExistsError(path)
    coords = {"latitude": data["latitude"], "longitude": data["longitude"]}
    ds = xr.Dataset(
        {
            k: (("latitude", "longitude"), v.astype("i1") if v.dtype == bool else v)
            for k, v in fields.items()
        },
        coords=coords,
        attrs=attrs or {},
    )
    for k in ds:
        unit = (
            "m3 s-1"
            if k.startswith("D_")
            or k
            in [
                "native_gross_up",
                "native_gross_down",
                "coarse_net_up",
                "coarse_net_down",
                "cancelled_up_down",
                "land_normal_indicator",
                "independent_H_remainder",
                "wet_inflow",
                "wet_outflow",
            ]
            else "m s-1"
            if k.startswith("S_")
            else "s-1"
            if k in ["div_velocity", "beta_expectation", "beta_residual"]
            or k.startswith("lambda")
            else "km"
            if "distance" in k
            else "1"
        )
        ds[k].attrs["units"] = unit
    ds.attrs["signs"] = (
        "D outward-positive; S=-D/A downward-positive; decomposition terms signed; positive parts only after total signed aggregation"
    )
    ds.to_netcdf(path, encoding={k: {"zlib": True, "complevel": 4} for k in ds})
