"""Read-only physical sensitivity diagnostics, never an advection implementation."""

import json
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.ndimage import label

from ssta_model.analysis.circulation import (
    RADIUS,
    coastal_stencil,
    finite_volume_subduction,
    spherical_divergence,
)
from ssta_model.analysis.mean_stress_verification import fingerprint

YEAR = 31557600.0


def weighted_stats(values, area, mask):
    """Area-weighted empirical distribution; quantiles use inverse weighted CDF."""
    a, w, m = np.asarray(values), np.asarray(area), np.asarray(mask, dtype=bool)
    if a.shape != w.shape or m.shape != a.shape or np.any(~np.isfinite(w) | (w <= 0)):
        raise ValueError("Matching fields and strictly positive finite areas required")
    use = m & np.isfinite(a)
    x, weights = a[use], w[use]
    if not x.size:
        return {"cells": 0, "area_m2": 0.0}
    order = np.argsort(x)
    xx = x[order]
    cdf = np.cumsum(weights[order])
    total = cdf[-1]
    return {
        "cells": int(x.size),
        "area_m2": float(total),
        "min": float(x.min()),
        "max": float(x.max()),
        "mean": float(np.sum(x * weights) / total),
        "rms": float(np.sqrt(np.sum(x * x * weights) / total)),
        "quantiles": {
            str(q): float(xx[min(np.searchsorted(cdf, q * total), len(xx) - 1)])
            for q in [0.01, 0.05, 0.5, 0.95, 0.99]
        },
    }


def interior(mask, rings):
    """Four-face-neighbour erosion, cyclic longitude; no bridge across missing cells."""
    result = np.asarray(mask, dtype=bool).copy()
    if rings < 0 or int(rings) != rings:
        raise ValueError("Nonnegative integer rings required")
    for _ in range(rings):
        result = coastal_stencil(result)
    return result


def point_decomposition(h, u, v, lat, lon):
    """Spherical point decomposition; comparison with FV requires an explicit residual."""
    h, u, v = map(lambda a: np.asarray(a, dtype=float), (h, u, v))
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    cosine = np.cos(phi[:, None])
    dx = (np.roll(h, -1, 1) - np.roll(h, 1, 1)) / (
        2 * (lam[1] - lam[0]) * RADIUS * cosine
    )
    dy = np.gradient(h, phi, axis=0) / RADIUS
    h_advection = -(u * dx + v * dy)
    velocity_divergence = -h * spherical_divergence(u, v, lat, lon)
    full = -spherical_divergence(h * u, h * v, lat, lon)
    valid = np.isfinite(h) & np.isfinite(u) & np.isfinite(v)
    return tuple(
        np.where(valid, a, np.nan) for a in [h_advection, velocity_divergence, full]
    )


def courant(u, v, lat, lon, seconds):
    """Cell-centre directional crossing estimate, spherical metres, velocity in m/s."""
    u, v = np.asarray(u), np.asarray(v)
    dx = RADIUS * np.cos(np.deg2rad(lat))[:, None] * abs(np.deg2rad(lon[1] - lon[0]))
    dy = RADIUS * abs(np.deg2rad(lat[1] - lat[0]))
    with np.errstate(invalid="ignore", divide="ignore"):
        result = seconds * (abs(u) / dx + abs(v) / dy)
    return np.where(dx > 1e-8, result, np.nan)


def periodic_labels(mask):
    """Four-neighbour components with a merged longitude seam."""
    labels, n = label(mask)
    parents = np.arange(n + 1)

    def root(k):
        while parents[k] != k:
            parents[k] = parents[parents[k]]
            k = parents[k]
        return k

    for a, b in zip(labels[:, 0], labels[:, -1], strict=True):
        if a and b:
            parents[root(b)] = root(a)
    for i in range(1, n + 1):
        parents[i] = root(i)
    return parents[labels]


def geometry(
    mask, area, ocean, active, lat, *, availability=None, latitude_limits=(-66.5, 77.5)
):
    availability = mask if availability is None else availability
    labels = periodic_labels(mask)
    sizes = np.bincount(labels.ravel(), weights=area.ravel())
    sizes[0] = 0
    counts = np.bincount(labels.ravel())
    counts[0] = 0
    ids = np.flatnonzero(counts)
    support = {
        "cells": int(mask.sum()),
        "area_m2": float(area[mask].sum()),
        "regions": int(len(ids)),
        "largest_region_cells": int(counts.max()),
        "largest_region_area_fraction": float(sizes.max() / sizes.sum()),
    }
    boundary = {
        k: 0
        for k in [
            "land",
            "inactive_ocean",
            "missing_active_velocity",
            "outside_velocity_latitudes",
            "regional_cut",
        ]
    }
    outside = (lat[:, None] < latitude_limits[0]) | (lat[:, None] > latitude_limits[1])
    for axis, shift in [(1, 1), (1, -1), (0, 1), (0, -1)]:
        neighbour = np.roll(mask, shift, axis=axis)
        available = np.roll(availability, shift, axis=axis)
        wet = np.roll(ocean, shift, axis=axis)
        act = np.roll(active, shift, axis=axis)
        beyond = np.roll(np.broadcast_to(outside, mask.shape), shift, axis=axis)
        faces = mask & ~neighbour
        boundary["land"] += int((faces & ~wet).sum())
        boundary["inactive_ocean"] += int((faces & wet & ~act).sum())
        boundary["missing_active_velocity"] += int(
            (faces & wet & act & ~available).sum()
        )
        boundary["regional_cut"] += int((faces & wet & act & available).sum())
        boundary["outside_velocity_latitudes"] += int(
            (faces & wet & act & beyond).sum()
        )
    support["boundary_owned_faces"] = boundary
    return support


def damping_summary(su, h, area, mask, gamma):
    use = mask & np.isfinite(su) & np.isfinite(h) & (h > 0)
    lam = np.where(use, np.maximum(-su, 0) / h, np.nan)
    equivalent = 1025 * 3990 * h * lam
    days = np.full(h.shape, np.nan)
    np.divide(1, lam * 86400, out=days, where=lam > 0)
    total = float(area[use].sum())
    return {
        "lambda_s-1": weighted_stats(lam, area, use),
        "gamma_W_m2_K": weighted_stats(equivalent, area, use),
        "positive_timescale_days": weighted_stats(days, area, use),
        "obduction_area_fraction": float(area[use & (su < 0)].sum() / total),
        "exceeds_surface_gamma_fraction": float(
            area[use & (equivalent > gamma)].sum() / total
        ),
        "short_timescale_fractions": {
            str(t): float(area[use & (days < t)].sum() / total)
            for t in [7, 30, 90, 365]
        },
    }


def audit(product, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    product = Path(product)
    manifest_path = product.with_suffix(".manifest.json")
    manifest = json.loads(manifest_path.read_text())
    protected = {
        str(product): fingerprint(product),
        str(manifest_path): fingerprint(manifest_path),
    }
    for p in manifest["source_fingerprints"]:
        if fingerprint(Path(p)) != manifest["source_fingerprints"][p]:
            raise ValueError(f"Source changed: {p}")
    if fingerprint(product) != manifest["output_fingerprint"]:
        raise ValueError("Candidate hash mismatch")
    with xr.open_dataset(product) as original:
        d = original.load()
    lat, lon = d.latitude.values, d.longitude.values
    area = d.model_cell_area.values
    active = d.model_active.values == 1
    ocean = d.ocean.values == 1
    h = d.H.values
    u = d.u_geo.values
    v = d.v_geo.values
    w = d.w_Ek.values
    ug, vg = d.u_Ek.values, d.v_Ek.values
    report = {
        "input_fingerprints": protected,
        "verification": {},
        "subduction": {},
        "damping": {},
        "advection": {},
    }
    for hemi in ["north", "south"]:
        with xr.open_dataset(
            f"data/processed/{hemi}_surface_h_era5_bilinear.nc"
        ) as orig:
            assert np.array_equal(
                d.H.sel(latitude=orig.latitude), orig.H, equal_nan=True
            )
        with xr.open_dataset(
            f"runs/historical_surface_flux_bilinear_h/{hemi}_sst.nc"
        ) as primary:
            assert np.array_equal(
                d.model_active.sel(latitude=primary.latitude), primary.input_valid
            )
    assert dict(d.sizes) == {"latitude": 721, "longitude": 1440}
    expected_units = {
        "tau_x": "N m-2",
        "tau_y": "N m-2",
        "M_x": "m2 s-1",
        "M_y": "m2 s-1",
        "u_geo": "m s-1",
        "v_geo": "m s-1",
        "u_Ek": "m s-1",
        "v_Ek": "m s-1",
        "w_Ek": "m s-1",
        "S_geo": "m s-1",
        "S_u": "m s-1",
        "lambda_obd": "s-1",
        "gamma_obd": "W m-2 K-1",
        "H": "m",
        "obduction_timescale_days": "d",
    }
    for key, unit in expected_units.items():
        assert d[key].attrs["units"] == unit and d[key].dims == (
            "latitude",
            "longitude",
        )
    np.testing.assert_allclose(
        d.gamma_obd, 1025 * 3990 * d.H * d.lambda_obd, rtol=0, atol=0, equal_nan=True
    )
    positive_time = np.full(h.shape, np.nan)
    np.divide(
        1, d.lambda_obd.values * 86400, out=positive_time, where=d.lambda_obd.values > 0
    )
    np.testing.assert_allclose(
        d.obduction_timescale_days, positive_time, rtol=5e-15, atol=0, equal_nan=True
    )

    np.testing.assert_allclose(d.S_u, d.S_geo - d.w_Ek, rtol=0, atol=0, equal_nan=True)
    np.testing.assert_allclose(
        d.lambda_obd, np.maximum(-d.S_u, 0) / d.H, rtol=0, atol=0, equal_nan=True
    )
    np.testing.assert_allclose(ug, d.M_x / d.H, rtol=0, atol=0, equal_nan=True)
    np.testing.assert_allclose(vg, d.M_y / d.H, rtol=0, atol=0, equal_nan=True)
    from ssta_model.analysis.circulation import ekman_pumping

    expected_mx, expected_my, expected_w = ekman_pumping(
        d.tau_x.values, d.tau_y.values, lat, lon, ocean=ocean
    )
    np.testing.assert_allclose(expected_w, w, rtol=0, atol=0, equal_nan=True)
    np.testing.assert_allclose(expected_mx, d.M_x, rtol=0, atol=0, equal_nan=True)
    np.testing.assert_allclose(expected_my, d.M_y, rtol=0, atol=0, equal_nan=True)
    gamma = manifest["surface_damping_configuration"]["surface_damping"]["gamma_w_m2_k"]
    report["verification"] = {
        "H_and_active_exact": True,
        "units_checked": expected_units,
        "relationships_exact": True,
        "pumping_recomputed_from_saved_means_exact": True,
        "raw_source_hashes_match_manifest": True,
        "surface_gamma": gamma,
    }
    a, b, point = point_decomposition(h, u, v, lat, lon)
    full = d.S_geo.values
    common = active & np.isfinite(a) & np.isfinite(b) & np.isfinite(full)
    values = {
        "H_gradient": a,
        "velocity_divergence": b,
        "point_sum": a + b,
        "point_flux": point,
        "FV": full,
        "minus_Ekman": -w,
        "total": d.S_u.values,
        "point_product_residual": point - a - b,
        "FV_decomposition_residual": full - a - b,
        "FV_minus_point_flux": full - point,
    }
    for name, x in values.items():
        report["subduction"][name] = weighted_stats(x * YEAR, area, common)
    rawmask = active & np.isfinite(u) & np.isfinite(v) & np.isfinite(h)
    masks = {"all": common}
    for rings in [1, 2, 4, 8]:
        masks[f"interior_{rings}"] = common & interior(rawmask, rings)
    masks["exclude_source_edges_2deg"] = (
        common & (lat[:, None] < 75.5) & (lat[:, None] > -64.5)
    )
    masks["exclude_source_edges_5deg"] = (
        common & (lat[:, None] < 72.5) & (lat[:, None] > -61.5)
    )
    report["subsets"] = {}
    for name, mask in masks.items():
        report["subsets"][name] = {
            "S_geo_m_year": weighted_stats(full * YEAR, area, mask),
            "total_m_year": weighted_stats(d.S_u.values * YEAR, area, mask),
            "damping": damping_summary(d.S_u.values, h, area, mask, gamma),
        }
    for name, mask in masks.items():
        locations = {}
        for key, choose in [("minimum", np.nanargmin), ("maximum", np.nanargmax)]:
            i, j = np.unravel_index(choose(np.where(mask, full, np.nan)), full.shape)
            locations[key] = {
                "latitude": float(lat[i]),
                "longitude": float(lon[j]),
                "H_m": float(h[i, j]),
                "u_m_s": float(u[i, j]),
                "v_m_s": float(v[i, j]),
            }
        report["subsets"][name]["extreme_locations"] = locations
    report["damping"]["authoritative"] = damping_summary(
        d.S_u.values, h, area, active, gamma
    )
    report["damping"]["point_operator"] = damping_summary(
        point - w, h, area, common, gamma
    )
    report["tail_geography"] = {}
    for threshold in [1000, 5000, 10000]:
        tail = common & (abs(full * YEAR) > threshold)
        den = float(area[tail].sum())
        report["tail_geography"][str(threshold)] = {
            "fraction_common_area": float(den / area[common].sum()),
            "fraction_tail_north75": float(area[tail & (lat[:, None] > 75)].sum() / den)
            if den
            else None,
            "interior4_fraction_tail": float(
                area[tail & interior(rawmask, 4)].sum() / den
            )
            if den
            else None,
        }
    report["extremes"] = []
    for sign in [-1, 1]:
        ranks = np.argsort(np.where(common, sign * full, -np.inf).ravel())[-10:][::-1]
        for flat in ranks:
            i, j = np.unravel_index(flat, h.shape)
            report["extremes"].append(
                {
                    "latitude": float(lat[i]),
                    "longitude": float(lon[j]),
                    "H_m": float(h[i, j]),
                    "u": float(u[i, j]),
                    "v": float(v[i, j]),
                    **{
                        k: float(x[i, j] * YEAR)
                        for k, x in values.items()
                        if np.isfinite(x[i, j])
                    },
                }
            )
    # Recompute the same native conservative operator, and its 0.5° counterpart
    # from exact subsampled native H/u/v and the SAME active mask policy.
    rows = np.flatnonzero((lat >= -66.5) & (lat <= 77.5))[::-1]
    reference, _, _ = finite_volume_subduction(
        np.where(active, h, np.nan)[rows], u[rows], v[rows], lat[rows], lon, ocean[rows]
    )
    np.testing.assert_allclose(reference, full[rows], rtol=0, atol=0, equal_nan=True)
    yr = rows[::2]
    xrng = np.arange(0, len(lon), 2)
    coarse, _, _ = finite_volume_subduction(
        np.where(active, h, np.nan)[np.ix_(yr, xrng)],
        u[np.ix_(yr, xrng)],
        v[np.ix_(yr, xrng)],
        lat[yr],
        lon[xrng],
        ocean[np.ix_(yr, xrng)],
    )
    native = full[np.ix_(yr, xrng)]
    coarse_common = np.isfinite(coarse) & np.isfinite(native)
    from ssta_model.data.model_inputs import spherical_cell_areas

    coarse_area = np.asarray(
        spherical_cell_areas(
            xr.Dataset(coords={"latitude": lat[yr], "longitude": lon[xrng]})
        )
    )
    report["resolution"] = {
        "native_sample": weighted_stats(native * YEAR, coarse_area, coarse_common),
        "coarse_same_inputs": weighted_stats(coarse * YEAR, coarse_area, coarse_common),
        "difference": weighted_stats(
            (native - coarse) * YEAR, coarse_area, coarse_common
        ),
    }
    report["damping"]["coarse_same_inputs"] = damping_summary(
        coarse - w[np.ix_(yr, xrng)],
        h[np.ix_(yr, xrng)],
        coarse_area,
        coarse_common,
        gamma,
    )
    report["damping"]["native_matched_coarse"] = damping_summary(
        d.S_u.values[np.ix_(yr, xrng)],
        h[np.ix_(yr, xrng)],
        coarse_area,
        coarse_common,
        gamma,
    )
    previous_path = Path("runs/circulation_reconstruction/subduction.npz")
    if previous_path.exists():
        with np.load(previous_path) as previous:
            order = np.argsort(previous["longitude"] % 360)
            comparison = coarse - previous["S_fv"][:, order]
            report["resolution"]["vs_existing_coarse_m_year"] = weighted_stats(
                comparison * YEAR, coarse_area, np.isfinite(comparison)
            )
    speeds = {"geostrophic": (u, v), "Ekman": (ug, vg), "combined": (u + ug, v + vg)}
    extra_maps = {}
    for name, (east, north) in speeds.items():
        support = (
            active & np.isfinite(east) & np.isfinite(north) & np.isfinite(h) & (h > 0)
        )
        info = geometry(
            support,
            area,
            ocean,
            active,
            lat,
            latitude_limits=(-85, 85) if name == "Ekman" else (-66.5, 77.5),
        )
        info["fraction_active_area"] = float(area[support].sum() / area[active].sum())
        info["valid_despite_missing_total_cells"] = int(
            (support & ~np.isfinite(d.S_u.values)).sum()
        )
        cfl = courant(east, north, lat, lon, 31 * 86400)
        info["CFL_31days"] = weighted_stats(cfl, area, support)
        info["speed_m_s"] = weighted_stats(np.hypot(east, north), area, support)
        ii, jj = np.unravel_index(
            np.nanargmax(np.where(support, cfl, np.nan)), cfl.shape
        )
        info["CFL_maximum_location"] = {
            "latitude": float(lat[ii]),
            "longitude": float(lon[jj]),
            "u_m_s": float(east[ii, jj]),
            "v_m_s": float(north[ii, jj]),
            "H_m": float(h[ii, jj]),
        }
        info["CFL_28days_max"] = float(np.nanmax(cfl[support]) * 28 / 31)
        info["one_hour_CFL_max"] = float(np.nanmax(cfl[support]) / 744)
        info["subcycles_31days_at_C0_8"] = int(np.ceil(np.nanmax(cfl[support]) / 0.8))
        dt = np.full(h.shape, np.nan)
        np.divide(0.8 * 31 * 86400, cfl, out=dt, where=cfl > 0)
        info["minimum_cell_crossing_dt_C0_8_hours"] = float(
            np.nanmin(dt[support]) / 3600
        )
        r = np.flatnonzero(
            (lat >= (-85 if name == "Ekman" else -66.5))
            & (lat <= (85 if name == "Ekman" else 77.5))
        )[::-1]
        rate, ar, _, faces = finite_volume_subduction(
            np.where(active, h, np.nan)[r],
            east[r],
            north[r],
            lat[r],
            lon,
            ocean[r],
            return_faces=True,
        )
        known = np.isfinite(rate)
        fe, fn = faces
        inward = (
            np.maximum(np.roll(fe, 1, axis=1), 0)
            + np.maximum(-fe, 0)
            + np.maximum(fn[:-1], 0)
            + np.maximum(-fn[1:], 0)
        )
        face_cfl = np.where(known, 31 * 86400 * inward / (h[r] * area[r]), np.nan)
        info["known_face_cells"] = int(known.sum())
        info["face_inflow_CFL_31days"] = weighted_stats(face_cfl, area[r], known)
        info["face_subcycles_C0_8"] = int(np.ceil(np.nanmax(face_cfl) / 0.8))
        report["advection"][name] = info
        extra_maps[f"{name}_support"] = support.astype("i1")
        extra_maps[f"{name}_CFL"] = np.where(support, cfl, np.nan)
        if name == "combined":
            combined_div = np.full(h.shape, np.nan)
            combined_div[r] = -rate
            extra_maps["transport_divergence_consistency_residual"] = (
                combined_div + d.S_u.values
            )
            report["combined_transport_vs_saved_Su"] = weighted_stats(
                (combined_div + d.S_u.values) * YEAR, area, active
            )
    regional = (
        active
        & np.isfinite(u + ug)
        & np.isfinite(v + vg)
        & (lat[:, None] >= -60)
        & (lat[:, None] <= -45)
    )
    labels = periodic_labels(regional)
    areas = np.bincount(labels.ravel(), weights=area.ravel())
    areas[0] = 0
    largest = regional & (labels == int(np.argmax(areas)))
    report["limited_SH45_60"] = geometry(
        largest,
        area,
        ocean,
        active,
        lat,
        availability=active & np.isfinite(u + ug) & np.isfinite(v + vg),
    )
    report["limited_SH45_60"]["CFL_31days"] = weighted_stats(
        courant(u + ug, v + vg, lat, lon, 31 * 86400), area, largest
    )
    extra_maps["limited_SH45_60"] = largest.astype("i1")
    # A review candidate with a two-cell supported exterior halo. Boundary
    # velocities can then be evaluated without filling missing ocean data.
    available = active & np.isfinite(u + ug) & np.isfinite(v + vg)
    eligible = interior(available, 2) & (lat[:, None] >= -60) & (lat[:, None] <= -45)
    region_labels = periodic_labels(eligible)
    region_area = np.bincount(region_labels.ravel(), weights=area.ravel())
    region_area[0] = 0
    halo_region = eligible & (region_labels == int(np.argmax(region_area)))
    report["limited_SH45_60_halo2"] = geometry(
        halo_region, area, ocean, active, lat, availability=available
    )
    report["limited_SH45_60_halo2"]["CFL_31days"] = weighted_stats(
        courant(u + ug, v + vg, lat, lon, 31 * 86400), area, halo_region
    )
    extra_maps["limited_SH45_60_halo2"] = halo_region.astype("i1")

    np.savez_compressed(
        output / "diagnostics.npz", latitude=lat, longitude=lon, **values, **extra_maps
    )
    # A one-dimensional donor-cell modified-equation scale, NOT a fitted 2-D
    # numerical diffusivity: estimate the cost of low-order explicit subcycling.
    east, north = speeds["combined"]
    support = active & np.isfinite(east) & np.isfinite(north)
    dx = RADIUS * np.cos(np.deg2rad(lat))[:, None] * np.deg2rad(0.25)
    dy = RADIUS * np.deg2rad(0.25)
    dt = 31 * 86400 / report["advection"]["combined"]["subcycles_31days_at_C0_8"]
    estimate = np.maximum(
        0.5 * abs(east) * dx * (1 - abs(east) * dt / dx),
        0.5 * abs(north) * dy * (1 - abs(north) * dt / dy),
    )
    report["donor_cell_diffusion_scale_m2_s"] = weighted_stats(estimate, area, support)
    report["donor_scale_exceeds_kappa_fraction"] = float(
        area[support & (estimate > 1000)].sum() / area[support].sum()
    )
    report["unchanged"] = all(fingerprint(Path(p)) == v for p, v in protected.items())
    assert report["unchanged"]
    (output / "audit.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    plot_audit(d, values, extra_maps, output, report)
    return report


def plot_audit(ds, values, maps, output, report):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    combined_u = ds.u_geo.values + ds.u_Ek.values
    combined_v = ds.v_geo.values + ds.v_Ek.values
    groups = [
        (
            "mean_velocity_CFL.png",
            [
                ("combined u", combined_u, 0.3, True, "m/s"),
                ("combined v", combined_v, 0.3, True, "m/s"),
                ("combined speed", np.hypot(combined_u, combined_v), 0.5, False, "m/s"),
                (
                    "combined CFL",
                    maps["combined_CFL"],
                    100,
                    False,
                    "31-day crossing number",
                ),
            ],
        ),
        (
            "subduction_decomposition.png",
            [
                (k, values[k] * YEAR, 2000, True, "m yr⁻¹")
                for k in [
                    "H_gradient",
                    "velocity_divergence",
                    "FV",
                    "FV_decomposition_residual",
                ]
            ],
        ),
        (
            "advection_coverage_CFL.png",
            [
                (
                    k,
                    maps[k],
                    100 if "CFL" in k else 1,
                    False,
                    "31-day crossing number" if "CFL" in k else "1=available",
                )
                for k in [
                    "combined_support",
                    "limited_SH45_60_halo2",
                    "combined_CFL",
                    "Ekman_CFL",
                ]
            ],
        ),
        (
            "obduction_hotspots.png",
            [
                ("lambda_obd", ds.lambda_obd.values, 1e-6, False, "s⁻¹"),
                ("gamma_obd", ds.gamma_obd.values, 100, False, "W m⁻² K⁻¹"),
                ("timescale", ds.obduction_timescale_days.values, 365, False, "days"),
                (
                    "transport_consistency",
                    maps["transport_divergence_consistency_residual"] * YEAR,
                    100,
                    True,
                    "m yr⁻¹",
                ),
            ],
        ),
    ]
    for filename, panels in groups:
        fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
        for ax, (name, a, limit, signed, units) in zip(
            axes.ravel(), panels, strict=True
        ):
            ax.set_facecolor("#dddddd")
            im = ax.pcolormesh(
                ds.longitude,
                ds.latitude,
                a,
                shading="nearest",
                cmap="RdBu_r" if signed else "viridis",
                vmin=-limit if signed else 0,
                vmax=limit,
                rasterized=True,
            )
            ax.set(title=name, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
            fig.colorbar(im, ax=ax, shrink=0.7, label=units)
        fig.suptitle(
            "Read-only circulation audit; colour saturation does not clip data"
        )
        fig.savefig(output / filename, dpi=150)
        plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    names = [
        "all",
        "interior_2",
        "interior_4",
        "interior_8",
        "exclude_source_edges_2deg",
        "exclude_source_edges_5deg",
    ]
    x = np.arange(len(names))
    for k, curve_name in [("min", "minimum"), ("max", "maximum"), ("rms", "area RMS")]:
        axes[0, 0].plot(
            x,
            [report["subsets"][n]["S_geo_m_year"][k] for n in names],
            marker="o",
            label=curve_name,
        )
    axes[0, 0].legend()
    axes[0, 0].set_ylabel("S_geo (m/year)")
    axes[0, 1].plot(
        x,
        [
            100 * report["subsets"][n]["damping"]["exceeds_surface_gamma_fraction"]
            for n in names
        ],
        marker="o",
    )
    axes[0, 1].set_ylabel("gamma_obd > surface gamma (% subset area)")
    for ax in axes[0]:
        ax.set_xticks(x, names, rotation=35, ha="right")
    for ax, name in zip(axes[1], ["H_gradient", "FV"], strict=True):
        im = ax.pcolormesh(
            ds.longitude,
            ds.latitude,
            values[name] * YEAR,
            vmin=-2000,
            vmax=2000,
            cmap="RdBu_r",
            shading="nearest",
            rasterized=True,
        )
        ax.scatter(
            [e["longitude"] for e in report["extremes"]],
            [e["latitude"] for e in report["extremes"]],
            s=10,
            facecolors="none",
            edgecolors="black",
        )
        ax.set(
            title=f"{name}: circles = 10 strongest of each sign",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        fig.colorbar(im, ax=ax, shrink=0.7, label="m/year")
    fig.savefig(output / "boundary_sensitivity_extremes.png", dpi=150)
    plt.close(fig)
