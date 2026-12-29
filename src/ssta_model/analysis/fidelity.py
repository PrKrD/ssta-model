"""Decoded fixed-layer temperature comparisons. No implicit xarray alignment."""

from math import fsum, sqrt

import numpy as np


def samples(ds, grid, month, elapsed):
    """Require the entire declared local schedule before selecting any common times."""
    t = ds.temperature_anomaly
    seconds = np.asarray(elapsed)
    if (
        t.dims != ("time", "latitude", "longitude")
        or t.attrs.get("units") != "K"
        or t.dtype.kind != "f"
        or seconds.ndim != 1
        or not seconds.size
        or seconds.dtype.kind not in "iu"
        or seconds[0] < 0
        or not np.all(seconds[1:] > seconds[:-1])
        or not np.array_equal(ds.elapsed_seconds.values, seconds)
        or not np.array_equal(
            ds.time.values, np.datetime64(month, "D") + seconds.astype("timedelta64[s]")
        )
        or any(
            not np.array_equal(ds[k].values, grid[k]) for k in ("latitude", "longitude")
        )
    ):
        raise ValueError("Incompatible field, units, coordinates or clock")
    return t


def common_times(reference, candidate, elapsed):
    """Yield every requested common positive time on two validated schedules."""
    left, right = reference.elapsed_seconds.values, candidate.elapsed_seconds.values
    shared = np.intersect1d(left[left > 0], right[right > 0])
    if not shared.size or not np.array_equal(shared, elapsed):
        raise ValueError("Missing or omitted common times")
    for t in shared:
        i, j = np.searchsorted(left, t), np.searchsorted(right, t)
        if reference.time.values[i] != candidate.time.values[j]:
            raise ValueError("Calendar mismatch")
        yield (
            int(t),
            reference[i].values.astype(float),
            candidate[j].values.astype(float),
        )


def relative(error, reference, floor):
    if not np.isfinite(floor) or floor < 0:
        raise ValueError("Invalid amplitude floor")
    ratio = error / reference if reference > floor else None
    return dict(
        rms_K=error,
        reference_K=reference,
        nrmse=ratio,
        percent=None if ratio is None else 100 * ratio,
        ill_conditioned=ratio is None,
    )


def moments(r, c, w, floor, detail):
    total = float(w.sum())

    def mean(x):
        return float(np.sum(w * x) / total)

    e = c - r
    out = dict(
        weight=total,
        bias_K=mean(e),
        mae_K=mean(abs(e)),
        **relative(sqrt(mean(e * e)), sqrt(mean(r * r)), floor),
    )
    if not detail:
        return out

    def quantile(x):
        order = np.argsort(x, kind="stable")
        weights = w[order]
        return np.interp(
            [0.95, 0.99], (np.cumsum(weights) - weights / 2) / total, x[order]
        ).tolist()

    a, b = r - mean(r), c - mean(c)
    sr, sc = sqrt(mean(a * a)), sqrt(mean(b * b)) if np.ptp(c) else 0.0
    defined = np.ptp(r) > 0 and sr > floor
    ratio = sc / sr if defined else None
    corr = (
        float(np.clip(mean(a * b) / (sr * sc), -1, 1))
        if defined and np.ptp(c) > 0 and sc > floor
        else None
    )
    return dict(
        out,
        correlation=corr,
        centred_K=sqrt(mean((e - mean(e)) ** 2)),
        std_ratio=ratio,
        variance_ratio=None if ratio is None else ratio**2,
        abs_error_K=quantile(abs(e)),
        abs_reference_K=quantile(abs(r)),
        abs_candidate_K=quantile(abs(c)),
    )


def field(reference, candidate, grid, time, *, region=None, floor=1e-14, detail=True):
    """One decoded pair; floor in K flags conditioning, not acceptance."""
    m = grid["active"]
    if m.dtype != bool or m.ndim != 2 or not m.any():
        raise ValueError("Invalid active support")
    for x in (reference, candidate):
        if (
            x.shape != m.shape
            or x.dtype.kind != "f"
            or not np.isfinite(x[m]).all()
            or not np.isnan(x[~m]).all()
        ):
            raise ValueError("Invalid temperature support")
    if region is not None:
        if (
            region.dtype != bool
            or region.shape != m.shape
            or (region & ~m).any()
            or not region.any()
        ):
            raise ValueError("Invalid region")
        m = region
    r, c = reference[m].astype(float), candidate[m].astype(float)
    area, depth = (grid[k][m].astype(float) for k in ("area", "H"))
    volume = area * depth
    if not (np.isfinite(volume) & (area > 0) & (volume > 0)).all():
        raise ValueError("Invalid weights")
    e = c - r
    i = int(np.argmax(abs(e)))
    y, x = (v[i] for v in np.nonzero(m))
    heat = 1025.0 * 3990.0 * volume * e
    q = fsum(heat)
    return dict(
        time=str(time),
        max_K=float(abs(e[i])),
        latitude=float(grid["latitude"][y]),
        longitude=float(grid["longitude"][x]),
        reference_range_K=[float(r.min()), float(r.max())],
        candidate_range_K=[float(c.min()), float(c.max())],
        heat_J=q,
        absolute_heat_J=float(abs(heat).sum()),
        heat_J_m2=q / float(area.sum()),
        area=moments(r, c, area, floor, detail),
        volume=moments(r, c, volume, floor, detail),
    )


def pool(rows, *, floor=1e-14):
    """Combine (duration seconds, summary) across time and disjoint domains."""
    rows = list(rows)
    if not rows or any(not np.isfinite(dt) or dt <= 0 for dt, _ in rows):
        raise ValueError("Invalid intervals")
    peak = max((row for _, row in rows), key=lambda x: x["max_K"])
    result = {k: peak[k] for k in ("max_K", "time", "latitude", "longitude")}
    for name in ("area", "volume"):
        pairs = [(dt * x[name]["weight"], x[name]) for dt, x in rows]

        def average(key, power=1):
            return fsum(w * x[key] ** power for w, x in pairs) / fsum(
                w for w, _ in pairs
            )

        result[name] = dict(
            bias_K=average("bias_K"),
            mae_K=average("mae_K"),
            **relative(
                sqrt(average("rms_K", 2)), sqrt(average("reference_K", 2)), floor
            ),
        )
    return result
