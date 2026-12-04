"""Array-only support, pair and prescribed-inflow diagnostics; no integrations."""

import numpy as np

from ssta_model.analysis import variability as stat
from ssta_model.analysis.modern_circulation import quantiles

DISTANCE_BINS_KM = np.array([0.0, 25.0, 50.0, 75.0, 100.0, 150.0, 200.0])
THRESHOLDS_K = (
    0.5,
    1.0,
    2.0,
)  # Original O02 distribution thresholds, descriptive only.
FACE_NAMES = {
    1: "supported_supported",
    2: "unsupported_unsupported",
    3: "support_adjacency_zero_flux",
    4: "actual_open_support_interface",
    5: "represented_physical_land",
    6: "active_inactive_wet_edge",
}


def classify_faces(active, core, ocean, east, south):
    """Every cardinal face touching active T; closed adjacency is not an open."""
    ids = np.arange(active.size).reshape(active.shape)
    parts = []
    for axis, a, b, flux in [
        (0, ids, np.roll(ids, -1, 1), east),
        (1, ids[:-1], ids[1:], south[:-1]),
    ]:
        a, b, f = a.ravel(), b.ravel(), flux.ravel()
        aa, bb = active.ravel()[a], active.ravel()[b]
        keep = aa | bb
        a, b, f = a[keep], b[keep], f[keep]
        aa, bb = aa[keep], bb[keep]
        ca, cb = core.ravel()[a], core.ravel()[b]
        oa, ob = ocean.ravel()[a], ocean.ravel()[b]
        if np.any((ca | cb) & ~np.isfinite(f)):
            raise ValueError("Unknown flux touches supported transport")
        code = np.full(len(a), 6, dtype="i1")
        code[oa != ob] = 5
        code[aa & bb & ca & cb] = 1
        code[aa & bb & ~ca & ~cb] = 2
        interface = aa & bb & (ca != cb)
        code[interface] = 3
        code[interface & (f != 0) & np.isfinite(f)] = 4
        parts.append((a, b, f, np.full(len(a), axis, dtype="i1"), code))
    return tuple(np.concatenate([p[i] for p in parts]) for i in range(5))


def cells_touching(pairs, selected, size):
    result = np.zeros(size, bool)
    result[pairs[selected].ravel()] = True
    return result


def pair_moments(value, pairs):
    difference = value[:, pairs[:, 1]] - value[:, pairs[:, 0]]
    mean = difference.mean(0)
    variance = np.var(difference, axis=0)
    mean_square = np.mean(difference * difference, axis=0)
    np.testing.assert_allclose(
        mean_square, mean * mean + variance, rtol=2e-13, atol=2e-15
    )
    return difference, mean, variance, mean_square


def pair_summary(difference, weight, *, quantile=False):
    if difference.shape[1] == 0:
        return {"pairs": 0}
    w = weight / weight.sum()
    mu = difference.mean(0)
    var = np.var(difference, axis=0)
    square = np.mean(difference * difference, axis=0)
    absolute = abs(difference)
    result = {
        "pairs": len(w),
        "mean_absolute_K": float(np.mean(absolute, axis=0) @ w),
        "RMS_K": float(np.sqrt(square @ w)),
        "mean_spatial_contrast_square_K2": float(mu * mu @ w),
        "temporal_variance_of_difference_K2": float(var @ w),
        "maximum_absolute_K": float(absolute.max()),
        "area_pair_time_fraction_exceeding": {
            str(t): float((absolute > t).mean(0) @ w) for t in THRESHOLDS_K
        },
        "pairs_exceeding_1K_month_fraction_p50_p95_max": quantiles(
            (absolute > 1).mean(0), w, [0.5, 0.95, 1.0]
        ),
        "weight_sum": float(weight.sum()),
    }
    if quantile:
        result["absolute_K_p50_p95_p99"] = quantiles(
            absolute, np.broadcast_to(w, difference.shape), [0.5, 0.95, 0.99]
        )
        lag = stat.acf(difference, maximum_lag=1)[0][0]
        finite = np.isfinite(lag)
        result["area_pair_mean_contrast_lag1"] = (
            float(np.average(lag[finite], weights=w[finite])) if finite.any() else None
        )
    return result


def linear_absolute_integral(before, after, duration, *, rk_dt=None):
    """Exact integral |linear prescribed T|; optional exact uniform RK trapezoid.

    This is available input history, not reconstruction of prognostic outflow.
    Units K s. Includes the one zero-crossing substep correction for discrete RK.
    """
    a, b = np.broadcast_arrays(np.asarray(before, float), np.asarray(after, float))
    if duration <= 0 or (
        rk_dt is not None
        and (rk_dt <= 0 or not np.isclose(duration / rk_dt, round(duration / rk_dt)))
    ):
        raise ValueError("Positive duration and complete uniform RK grid required")
    crossed = a * b < 0
    result = 0.5 * duration * (abs(a) + abs(b))
    total = abs(a) + abs(b)
    exact = np.divide(
        0.5 * duration * (a * a + b * b), total, out=np.zeros_like(a), where=total > 0
    )
    result = np.where(crossed, exact, result)
    if rk_dt is not None:
        crossing = np.divide(-a * duration, b - a, out=np.zeros_like(a), where=crossed)
        u = np.mod(crossing, rk_dt)
        result += np.where(crossed, abs(b - a) / duration * u * (rk_dt - u), 0)
    return result


def reservoir_endpoints(control, supported, unsupported):
    return 0.5 * (control[:, supported] + control[:, unsupported])


def footprint_interfaces(operator, pairs, native_interfaces, common_pairs):
    """Exact native interface links across retained adjacent observation rows.

    Only positive original overlap weights count; no interpolated or one-sided
    observation is introduced. Interfaces within one footprint are distinguished.
    """
    csc = operator.tocsc(copy=True)
    if np.any(csc.data < 0):
        raise ValueError("Physical overlap weights must be nonnegative")
    csc.eliminate_zeros()
    size = operator.shape[0]
    lookup = {tuple(sorted(map(int, p))): i for i, p in enumerate(common_pairs)}
    crossing = np.zeros(len(common_pairs), bool)
    inside = np.zeros(size, bool)
    for a, b in pairs[native_interfaces]:
        left = csc.indices[csc.indptr[a] : csc.indptr[a + 1]]
        right = csc.indices[csc.indptr[b] : csc.indptr[b + 1]]
        for i in left:
            for j in right:
                if i == j:
                    inside[i] = True
                else:
                    k = lookup.get(tuple(sorted((int(i), int(j)))))
                    if k is not None:
                        crossing[k] = True
    return crossing, inside
