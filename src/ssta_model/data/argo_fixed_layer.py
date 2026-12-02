"""Temperature-only fixed-layer observation operators; no model integration.

A source temperature convention is never converted or relabelled here. Vertical
means are linear, float64, and require every sample with a positive quadrature
weight. Missing samples below H therefore do not invalidate a supported layer.
"""

import re

import numpy as np


def monthly_coordinates(coordinate):
    """Decode RG midpoint month labels, retaining true calendar interval bounds.

    RG's non-CF 'months since' coordinate labels monthly analyses, not a
    constant-duration unit. Midpoints below are explicit calendar labels.
    """
    match = re.fullmatch(
        r"months since (\d{4}-\d{2})-01(?: 00:00:00)?",
        coordinate.attrs.get("units", ""),
    )
    values = np.asarray(coordinate.values, dtype=float)
    if not match or coordinate.attrs.get("calendar", "standard") not in [
        "standard",
        "gregorian",
        "proleptic_gregorian",
    ]:
        raise ValueError("Unverified RG monthly time convention")
    if (
        values.ndim != 1
        or not len(values)
        or not np.isfinite(values).all()
        or not np.all(values % 1 == 0.5)
    ):
        raise ValueError("RG dates must be finite half-integer month labels")
    offsets = np.floor(values).astype(int)
    if len(offsets) > 1 and not np.all(np.diff(offsets) == 1):
        raise ValueError("Duplicate, missing or non-monotonic months")
    months = np.datetime64(match[1], "M") + offsets
    bounds = np.stack(
        [months.astype("datetime64[s]"), (months + 1).astype("datetime64[s]")], axis=1
    )
    midpoints = bounds[:, 0] + (bounds[:, 1] - bounds[:, 0]) // 2
    return months, midpoints, bounds


def normalise_source(dataset):
    """Validate named axes, sort latitude/pressure, and wrap longitude once."""
    for name in ["LATITUDE", "LONGITUDE", "PRESSURE"]:
        values = dataset[name].values
        if dataset[name].dims != (name,) or not np.isfinite(values).all():
            raise ValueError(f"Invalid coordinate {name}")
        diff = np.diff(values)
        if not (np.all(diff > 0) or np.all(diff < 0)):
            raise ValueError(f"Duplicate/non-monotonic {name}")
    lon = (dataset.LONGITUDE.values.astype(float) + 180) % 360 - 180
    if len(np.unique(lon)) != len(lon):
        raise ValueError("Duplicate longitude seam")
    result = dataset.assign_coords(LONGITUDE=lon).sortby(
        ["LATITUDE", "LONGITUDE", "PRESSURE"]
    )
    if (
        not np.allclose(np.diff(result.LATITUDE), 1)
        or not np.allclose(np.diff(result.LONGITUDE), 1)
        or result.sizes["LONGITUDE"] != 360
    ):
        raise ValueError(
            "This operator requires verified complete one-degree RG footprints"
        )
    if (
        dataset.PRESSURE.attrs.get("units") != "dbar"
        or dataset.PRESSURE.attrs.get("positive") != "down"
    ):
        raise ValueError(
            "Pressure must be verified sea pressure in dbar, positive down"
        )
    for key, dimensions in [
        ("ARGO_TEMPERATURE_MEAN", {"PRESSURE", "LATITUDE", "LONGITUDE"}),
        ("ARGO_TEMPERATURE_ANOMALY", {"TIME", "PRESSURE", "LATITUDE", "LONGITUDE"}),
    ]:
        if set(result[key].dims) != dimensions:
            raise ValueError(f"Unexpected named dimensions for {key}")
    return result


def pressure_depth(pressure, latitude):
    import gsw

    p, lat = np.asarray(pressure, float), np.asarray(latitude, float)
    if (
        p.ndim != 1
        or lat.ndim != 1
        or not np.isfinite(p).all()
        or not np.isfinite(lat).all()
        or np.any(p < 0)
        or np.any(abs(lat) > 90)
        or not np.all(np.diff(p) > 0)
    ):
        raise ValueError("Invalid pressure/latitude coordinates")
    z = -gsw.z_from_p(p[:, None], lat[None, :])
    if not np.all(np.diff(z, axis=0) > 0):
        raise ValueError("Depth must increase monotonically")
    return z


def vertical_weights(depths, H):
    """Piecewise-linear trapezoids, lower-bound interpolation, constant surface.

    depths has shape(level,column); H has shape(column). H shallower than the
    first level is allowed only via the explicitly stated constant approximation.
    Unsupported H returns an all-NaN column, never deep extrapolation.
    """
    z, h = np.asarray(depths, float), np.asarray(H, float)
    if (
        z.ndim != 2
        or h.shape != z.shape[1:]
        or not np.isfinite(z).all()
        or np.any(z < 0)
        or not np.all(np.diff(z, axis=0) > 0)
    ):
        raise ValueError("Unsupported depth/H geometry")
    good = np.isfinite(h) & (h > 0) & (h <= z[-1])
    weights = np.zeros_like(z)
    weights[0] = np.minimum(np.maximum(h, 0), z[0])
    for k in range(len(z) - 1):
        length = np.clip(h - z[k], 0, z[k + 1] - z[k])
        right = length**2 / (2 * (z[k + 1] - z[k]))
        weights[k] += length - right
        weights[k + 1] += right
    np.divide(weights, h[None], out=weights, where=good[None])
    weights[:, ~good] = np.nan
    return weights


def apply_vertical(profile, weights):
    profile, weights = np.asarray(profile, float), np.asarray(weights, float)
    if profile.shape != weights.shape:
        raise ValueError("Profile/quadrature shapes differ")
    good = np.isfinite(weights).all(axis=0) & np.all(
        (weights <= 0) | np.isfinite(profile), axis=0
    )
    result = np.sum(np.where(np.isfinite(profile), profile, 0) * weights, axis=0)
    return np.where(good, result, np.nan)


def supported_depth(profile, depths):
    """Last depth supported without crossing any missing sample from the top."""
    finite = np.isfinite(profile)
    prefix = np.logical_and.accumulate(finite, axis=0)
    return np.max(np.where(prefix, depths, 0), axis=0)


def climatology(values, months, reference, minimum_count):
    """No detrending, global recentering, standardisation or zero filling."""
    values = np.asarray(values, float)
    month_ids = months.astype(int) % 12
    means, counts = [], []
    for month in range(12):
        sample = values[reference & (month_ids == month)]
        count = np.isfinite(sample).sum(axis=0)
        mean = np.full(values.shape[1:], np.nan)
        np.divide(
            np.nansum(sample, axis=0), count, out=mean, where=count >= minimum_count
        )
        means.append(mean)
        counts.append(count)
    means, counts = np.array(means), np.array(counts)
    anomalies = values - means[month_ids]
    return means, counts, anomalies


def spherical_overlaps(
    latitude, longitude, area, active, target_latitude, target_longitude
):
    """Actual spherical rectangular overlap scaled by authoritative native area.

    Native model cells are 0.25 degrees, including clipped polar footprints;
    target one-degree footprints use coordinate-midpoint bounds. No wet-area
    extrapolation or inferred bathymetric fraction is introduced.
    """
    if not np.array_equal(np.asarray(target_longitude), np.arange(-179.5, 180)):
        raise ValueError("Expected complete wrapped one-degree longitude footprints")
    indices = np.flatnonzero(active)
    y, x = np.unravel_index(indices, active.shape)
    lat = np.asarray(latitude)[y]
    lon = (np.asarray(longitude)[x] + 180) % 360 - 180
    south, north = np.maximum(-90, lat - 0.125), np.minimum(90, lat + 0.125)
    west, east = lon - 0.125, lon + 0.125
    denominator = np.sin(np.deg2rad(north)) - np.sin(np.deg2rad(south))
    lower = target_latitude[0] - 0.5
    result = []
    for dy in [0, 1]:
        iy = np.floor(south - lower).astype(int) + dy
        overlap = np.maximum(
            0,
            np.sin(np.deg2rad(np.minimum(north, lower + iy + 1)))
            - np.sin(np.deg2rad(np.maximum(south, lower + iy))),
        )
        for dx in [0, 1]:
            ix = np.floor(west + 180).astype(int) + dx
            width = np.maximum(
                0, np.minimum(east, -179 + ix) - np.maximum(west, -180 + ix)
            )
            weight = area.ravel()[indices] * overlap / denominator * width / 0.25
            use = (iy >= 0) & (iy < len(target_latitude)) & (weight > 0)
            result.append(
                (
                    iy[use] * len(target_longitude) + ix[use] % len(target_longitude),
                    indices[use],
                    weight[use],
                )
            )
    return tuple(np.concatenate([r[k] for r in result]) for k in range(3))


def aggregate_quadrature(rows, overlap_area, H, depths):
    """Volume-average local-H quadratures without replacing H by its mean.

    depths(level,target_cell) and rows(contribution) permit bounded subgrid work.
    Returned coefficients act on one mapped profile per target footprint.
    """
    n = depths.shape[1]
    volume = np.bincount(rows, weights=overlap_area * H, minlength=n)
    result = np.zeros(depths.shape)
    for start in range(0, len(rows), 20000):
        sl = slice(start, start + 20000)
        r, a, h = rows[sl], overlap_area[sl], H[sl]
        weights = vertical_weights(depths[:, r], h)
        if not np.isfinite(weights).all():
            raise ValueError("Native H exceeds source vertical coordinate")
        for k in range(len(depths)):
            result[k] += np.bincount(r, weights=weights[k] * a * h, minlength=n)
    np.divide(result, volume[None], out=result, where=volume[None] > 0)
    result[:, volume == 0] = np.nan
    return result
