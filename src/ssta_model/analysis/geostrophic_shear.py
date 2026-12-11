"""Relative-pressure geostrophy and fixed-H quadrature; no circulation promotion."""

import numpy as np

from ssta_model.analysis.circulation import OMEGA
from ssta_model.physics.ekman_mean_gradient import RADIUS


def dynamic_height(SA, CT, pressure, required):
    """GSW on contiguous prefixes only; never let a missing bottle be bridged."""
    import gsw

    sa, ct = np.asarray(SA, float), np.asarray(CT, float)
    p = np.asarray(pressure, float)
    if (
        sa.shape != ct.shape
        or sa.shape[0] != len(p)
        or p[0] != 2.5
        or not np.all(np.diff(p) > 0)
    ):
        raise ValueError("Require common increasing sea pressure from2.5dbar")
    valid = np.isfinite(sa) & np.isfinite(ct) & (sa >= 0)
    count = np.minimum(np.logical_and.accumulate(valid, axis=0).sum(0), required)
    result = np.full_like(sa, np.nan)
    for n in np.unique(count):
        if n < 2:
            continue
        selected = np.flatnonzero(count == n)
        result[:n, selected] = gsw.geo_strf_dyn_height(
            sa[:n, selected],
            ct[:n, selected],
            p[:n],
            p_ref=2.5,
            axis=0,
            max_dp=1.0,
            interp_method="pchip",
        )
    if np.isfinite(result[0]).any():
        np.testing.assert_array_equal(result[0, np.isfinite(result[0])], 0)
    return result


def relative_velocity(psi, latitude, longitude, north_wet=None, east_wet=None):
    """East/north m/s on pressure surfaces; face values then strict collocation."""
    x = np.asarray(psi, float)
    lat = np.asarray(latitude, float)
    lon = np.asarray(longitude, float)
    if (
        x.shape[-2:] != (len(lat), len(lon))
        or not np.allclose(np.diff(lat), np.diff(lat)[0])
        or not np.allclose(np.diff(lon), np.diff(lon)[0])
    ):
        raise ValueError(
            "Uniform complete latitude/longitude hydrographic grid required"
        )
    if not np.isclose(lon[-1] - lon[0] + lon[1] - lon[0], 360):
        raise ValueError("Cyclic longitude required")
    f = 2 * OMEGA * np.sin(np.deg2rad(lat))
    fmid = 2 * OMEGA * np.sin(np.deg2rad(0.5 * (lat[:-1] + lat[1:])))
    dy = RADIUS * np.deg2rad(lat[1] - lat[0])
    dx = RADIUS * np.cos(np.deg2rad(lat)) * np.deg2rad(lon[1] - lon[0])
    northface = np.full_like(x[..., :-1, :], np.nan)
    np.divide(
        -(x[..., 1:, :] - x[..., :-1, :]),
        (fmid * dy)[:, None],
        out=northface,
        where=fmid[:, None] != 0,
    )
    eastface = np.full_like(x, np.nan)
    np.divide(
        np.roll(x, -1, axis=-1) - x,
        (f * dx)[:, None],
        out=eastface,
        where=(f * dx)[:, None] != 0,
    )
    if north_wet is not None:
        northface = np.where(north_wet, northface, np.nan)
    if east_wet is not None:
        eastface = np.where(east_wet, eastface, np.nan)
    u = np.full_like(x, np.nan)
    u[..., 1:-1, :] = 0.5 * (northface[..., :-1, :] + northface[..., 1:, :])
    v = 0.5 * (eastface + np.roll(eastface, 1, axis=-1))
    return u, v


def integrate_product(depth, first, second, H):
    """Exact product of two depth-linear profiles through H; constant top cap."""
    z = np.asarray(depth, float)
    a = np.asarray(first, float)
    b = np.asarray(second, float)
    h = np.asarray(H, float)
    if (
        a.shape != b.shape
        or a.shape[-1] != len(z)
        or np.any(np.diff(z) <= 0)
        or z[0] <= 0
    ):
        raise ValueError("Supported increasing geometric depths required")
    if np.any(h <= 0) or np.any(h > z[-1]):
        raise ValueError("No bottom extrapolation")
    result = np.minimum(h, z[0]) * a[..., 0] * b[..., 0]
    for i in range(len(z) - 1):
        length = np.clip(h - z[i], 0, z[i + 1] - z[i])
        f = length / (z[i + 1] - z[i])
        ar = a[..., i] + f * (a[..., i + 1] - a[..., i])
        br = b[..., i] + f * (b[..., i + 1] - b[..., i])
        term = (
            length
            * (
                2 * a[..., i] * b[..., i]
                + a[..., i] * br
                + ar * b[..., i]
                + 2 * ar * br
            )
            / 6
        )
        result = result + np.where(length > 0, term, 0)
    return result


def conservative_divergence(transport, latitude, longitude, area):
    """Shared-face m3/s divergence; unknown faces remain unknown, never walls."""
    m = np.asarray(transport, float)
    lat = np.asarray(latitude, float)
    lon = np.asarray(longitude, float)
    if m.shape != (len(lat), len(lon), 2):
        raise ValueError("East/north centre transports required")
    dphi = np.deg2rad(lat[1] - lat[0])
    dlambda = np.deg2rad(lon[1] - lon[0])
    if dphi <= 0 or dlambda <= 0:
        raise ValueError("Ascending grid required")
    east = 0.5 * (m[:, :, 0] + np.roll(m[:, :, 0], -1, axis=1)) * RADIUS * dphi
    north = (
        0.5
        * (m[:-1, :, 1] + m[1:, :, 1])
        * RADIUS
        * np.cos(np.deg2rad(0.5 * (lat[:-1] + lat[1:])))[:, None]
        * dlambda
    )
    n = np.full_like(east, np.nan)
    s = np.full_like(east, np.nan)
    n[:-1] = north
    s[1:] = north
    D = east - np.roll(east, 1, axis=1) + n - s
    valid = np.isfinite(D) & np.isfinite(area) & (area > 0)
    sel = valid.astype(int)
    face_e = sel - np.roll(sel, -1, axis=1)
    face_n = sel[:-1] - sel[1:]
    ledger = np.sum(np.where(face_e != 0, east * face_e, 0)) + np.sum(
        np.where(face_n != 0, north * face_n, 0)
    )
    signed = np.sum(D[valid])
    scale = max(float(np.sum(abs(D[valid]))), float(abs(ledger)), 1.0)
    error = abs(signed - ledger) / scale
    if error > 1e-12:
        raise ValueError("Shared-face divergence ledger failed")
    return D, np.divide(D, area, out=np.full_like(D, np.nan), where=valid), float(error)


def complete_footprint(actual_area, authoritative_rectangle_area, full_domain):
    """Require original-area equality, not equality to a substituted nominal sphere."""
    return np.asarray(full_domain, bool) & np.isclose(
        actual_area, authoritative_rectangle_area, rtol=2e-12, atol=1e-3
    )
