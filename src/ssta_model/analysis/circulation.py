"""Offline circulation diagnostics; never used by the SST integration.

Transport is m²/s, velocity and upward Ekman pumping are m/s. Positive
subduction is downward: S = -div(H v_geo) - w_Ek. Unsupported values stay NaN.
"""

import numpy as np

RADIUS = 6_371_000.0
OMEGA = 7.2921e-5
SECONDS_PER_YEAR = 31_557_600.0


def _grid(latitude, longitude, shape, *, periodic=True):
    lat, lon = np.asarray(latitude, dtype=float), np.asarray(longitude, dtype=float)
    if shape != (lat.size, lon.size) or min(lat.size, lon.size) < 3:
        raise ValueError("Fields must match at least three latitude/longitude centres")
    for coord in (lat, lon):
        steps = np.diff(coord)
        if not np.isfinite(coord).all() or not np.allclose(steps, steps[0]):
            raise ValueError("Coordinates must be finite and uniformly spaced")
        if steps[0] == 0:
            raise ValueError("Coordinates must be strictly monotonic")
    if np.diff(lon)[0] <= 0 or np.any(abs(lat) > 90):
        raise ValueError("Longitude must increase; latitude must lie within the poles")
    if periodic and not np.isclose(lon[-1] - lon[0] + lon[1] - lon[0], 360):
        raise ValueError(
            "Use a unique periodic longitude grid, without duplicate endpoint"
        )
    return np.deg2rad(lat), np.deg2rad(lon)


def unique_longitude(longitude, *fields):
    """Drop a duplicate 360° endpoint explicitly; never average unequal seam values.

    Callers must compare the two endpoints before choosing the retained west value.
    """
    lon = np.asarray(longitude)
    if any(np.asarray(a).shape[-1] != lon.size for a in fields):
        raise ValueError("Field longitude dimensions differ")
    duplicate = lon.size > 1 and np.isclose(lon[-1] - lon[0], 360)
    end = -1 if duplicate else None
    return (lon[:end], *(np.asarray(a)[..., :end] for a in fields))


def legacy_geostrophy(height_m, latitude, longitude):
    """Recovered partner method, including its nonperiodic duplicated seam.

    Constants and ±3° exclusion are established by exact comparison with the
    archived arrays, rather than adopted as a new production reconstruction.
    """
    height = np.asarray(height_m, dtype=float)
    phi, lam = _grid(latitude, longitude, height.shape, periodic=False)
    f = np.where(abs(np.asarray(latitude)) >= 3, 2 * OMEGA * np.sin(phi), np.nan)
    east = -9.81 * np.gradient(height, phi, axis=0) / (RADIUS * f[:, None])
    north = (
        9.81
        * np.gradient(height, lam, axis=1)
        / (RADIUS * np.cos(phi[:, None]) * f[:, None])
    )
    return east, north


def spherical_divergence(east, north, latitude, longitude):
    """Cyclic centred longitude and NumPy latitude derivative of vector flux.

    First/last latitude rows are one-sided. NaN neighbours propagate. At exact
    poles the output is unavailable; no polar extrapolation is attempted.
    """
    east, north = np.asarray(east, dtype=float), np.asarray(north, dtype=float)
    phi, lam = _grid(latitude, longitude, east.shape)
    if north.shape != east.shape:
        raise ValueError("Vector component shapes differ")
    cosine = np.cos(phi[:, None])
    dx = (np.roll(east, -1, axis=1) - np.roll(east, 1, axis=1)) / (
        2 * (lam[1] - lam[0])
    )
    dy = np.gradient(north * cosine, phi, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        result = (dx + dy) / (RADIUS * cosine)
    return np.where(abs(cosine) > 1e-12, result, np.nan)


def coastal_stencil(ocean):
    """Centre and four derivative neighbours must be ocean; longitude wraps."""
    ocean = np.asarray(ocean, dtype=bool)
    safe = ocean & np.roll(ocean, 1, axis=1) & np.roll(ocean, -1, axis=1)
    safe[1:-1] &= ocean[:-2] & ocean[2:]
    safe[[0, -1]] = False
    return safe


def ekman_pumping(tau_x, tau_y, latitude, longitude, *, ocean=None):
    """Return Mx, My (m²/s), upward w (m/s), with partner's 10–85° f cutoff.

    Optional ocean mask applies the four-neighbour coastal stencil to pumping.
    Stress is surface stress on the ocean in N/m², east/north positive. This
    differentiates tau/f, including the latitude dependence of f.
    """
    tx, ty = np.asarray(tau_x, dtype=float), np.asarray(tau_y, dtype=float)
    phi, _ = _grid(latitude, longitude, tx.shape)
    if ty.shape != tx.shape:
        raise ValueError("Stress component shapes differ")
    use = (abs(np.asarray(latitude)) >= 10) & (abs(np.asarray(latitude)) <= 85)
    f = np.where(use, 2 * OMEGA * np.sin(phi), np.nan)[:, None]
    mx, my = ty / (1025 * f), -tx / (1025 * f)
    w = spherical_divergence(mx, my, latitude, longitude)
    if ocean is not None:
        if np.shape(ocean) != tx.shape:
            raise ValueError("Ocean mask shape differs")
        w = np.where(coastal_stencil(ocean), w, np.nan)
        mx, my = np.where(ocean, mx, np.nan), np.where(ocean, my, np.nan)
    return mx, my, w


def subduction(geostrophic, pumping):
    """Downward-positive total on common support; missing components stay missing."""
    geo, w = np.asarray(geostrophic), np.asarray(pumping)
    if geo.shape != w.shape:
        raise ValueError("Subduction component shapes differ")
    return np.where(np.isfinite(geo) & np.isfinite(w), geo - w, np.nan)


def finite_volume_subduction(
    depth, east, north, latitude, longitude, ocean, *, return_faces=False
):
    """Conservative spherical -div(Hv), with unsupported ocean faces missing.

    Adapted from globetest app/subduction.py's shared-face construction. Coast
    faces have zero normal flux. Unlike that code's wet-side extrapolation,
    missing ocean neighbours and open latitude edges invalidate adjacent rates.
    No unavailable velocity is filled. Budget closes over the supported subset,
    including its known outward face fluxes; this is not a full-ocean budget.
    With return_faces=True, append the actual east/north oriented face fluxes
    (m³/s) for independent connected-region budgets; default results are unchanged.
    """
    h, u, v = (np.asarray(a, dtype=float) for a in (depth, east, north))
    phi, lam = _grid(latitude, longitude, h.shape)
    if not np.all(np.diff(phi) > 0):
        raise ValueError("Finite-volume latitude must increase")
    if not (u.shape == v.shape == np.shape(ocean) == h.shape):
        raise ValueError("Transport/mask shapes differ")
    edges = np.r_[
        phi[0] - (phi[1] - phi[0]) / 2,
        (phi[:-1] + phi[1:]) / 2,
        phi[-1] + (phi[-1] - phi[-2]) / 2,
    ]
    if np.any(abs(edges) > np.pi / 2):
        raise ValueError("Finite-volume cell edges cross the poles")
    ocean = np.asarray(ocean, dtype=bool)
    wet = ocean & np.isfinite(h) & (h > 0) & np.isfinite(u) & np.isfinite(v)
    tx, ty = h * u, h * v
    east_face = np.full(h.shape, np.nan)
    shared = wet & np.roll(wet, -1, axis=1)
    coast = ~ocean | ~np.roll(ocean, -1, axis=1)
    east_face[coast] = 0
    east_face[shared] = (
        (tx + np.roll(tx, -1, axis=1)) * 0.5 * RADIUS * (phi[1] - phi[0])
    )[shared]
    north_face = np.full((h.shape[0] + 1, h.shape[1]), np.nan)
    shared = wet[:-1] & wet[1:]
    coast = ~ocean[:-1] | ~ocean[1:]
    interior = north_face[1:-1]
    interior[coast] = 0
    interior[shared] = (
        0.5
        * (ty[:-1] + ty[1:])
        * RADIUS
        * np.cos(edges[1:-1, None])
        * (lam[1] - lam[0])
    )[shared]
    area = np.broadcast_to(
        (RADIUS**2 * (lam[1] - lam[0]) * np.diff(np.sin(edges)))[:, None],
        h.shape,
    )
    outward = east_face - np.roll(east_face, 1, axis=1)
    outward += north_face[1:] - north_face[:-1]
    rate = np.where(wet & np.isfinite(outward), -outward / area, np.nan)
    supported = np.isfinite(rate)
    # Known face contributions across this particular supported subset.
    east_coefficient = supported.astype(int) - np.roll(supported, -1, axis=1)
    north_coefficient = np.zeros_like(north_face, dtype=int)
    north_coefficient[1:] += supported
    north_coefficient[:-1] -= supported
    boundary = float(
        np.sum(
            east_face[east_coefficient != 0] * east_coefficient[east_coefficient != 0]
        )
        + np.sum(
            north_face[north_coefficient != 0]
            * north_coefficient[north_coefficient != 0]
        )
    )
    integral = float(np.sum(rate[supported] * area[supported]))
    result = (
        rate,
        area,
        {
            "usable_cells": int(wet.sum()),
            "supported_cells": int(supported.sum()),
            "unsupported_usable_cells": int((wet & ~supported).sum()),
            "area_integral_m3_s": integral,
            "outward_boundary_m3_s": boundary,
            "closure_residual_m3_s": integral + boundary,
        },
    )
    if return_faces:
        return (*result, (east_face, north_face))
    return result


def strict_periodic_interpolation(field, latitude, longitude, target_lat, target_lon):
    """Bilinear diagnostic sampling; every positive-weight corner must be finite.

    No latitude extrapolation or renormalisation around missing corners. Zero
    numerator bookkeeping is accompanied by an independently interpolated mask.
    """
    from scipy.interpolate import RegularGridInterpolator

    a = np.asarray(field, dtype=float)
    _grid(latitude, longitude, a.shape)
    lat, lon = np.asarray(latitude), np.asarray(longitude)
    if lat[0] > lat[-1]:
        lat, a = lat[::-1], a[::-1]
    x = (np.asarray(target_lon) - lon[0]) % 360 + lon[0]
    yy, xx = np.meshgrid(target_lat, x, indexing="ij")
    points = np.stack([yy.ravel(), xx.ravel()], axis=-1)
    axis = np.r_[lon, lon[0] + 360]

    def interpolate(values):
        extended = np.c_[values, values[:, 0]]
        return RegularGridInterpolator(
            (lat, axis), extended, bounds_error=False, fill_value=np.nan
        )(points).reshape(yy.shape)

    coverage = interpolate(np.isfinite(a).astype(float))
    numerator = interpolate(np.where(np.isfinite(a), a, 0))
    return np.where(coverage >= 1 - 1e-12, numerator, np.nan)


def periodic_geostrophy(height_m, latitude, longitude):
    """Ordinary geostrophy from unique MDT centres with a cyclic zonal gradient.

    Retains the recovered constants, latitude derivative and ±3° gap. This
    diagnostic repairs only the derivative seam; it does not extend coverage or
    borrow the prototype's equatorial spline/coastal one-sided estimates.
    """
    height = np.asarray(height_m, dtype=float)
    phi, lam = _grid(latitude, longitude, height.shape)
    east, _ = legacy_geostrophy(height, latitude, longitude)
    f = np.where(abs(np.asarray(latitude)) >= 3, 2 * OMEGA * np.sin(phi), np.nan)
    gradient = (np.roll(height, -1, axis=1) - np.roll(height, 1, axis=1)) / (
        2 * (lam[1] - lam[0])
    )
    north = 9.81 * gradient / (RADIUS * np.cos(phi[:, None]) * f[:, None])
    source_valid = np.isfinite(height)
    return np.where(source_valid, east, np.nan), np.where(source_valid, north, np.nan)
