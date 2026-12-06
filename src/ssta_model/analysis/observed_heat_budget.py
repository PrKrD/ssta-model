"""Finite-interval observation diagnostics, never an ocean integrator."""

import numpy as np
from scipy.sparse import diags


def intervals(time, bounds):
    time = np.asarray(time).astype("datetime64[ns]")
    bounds = np.asarray(bounds).astype("datetime64[ns]")
    if bounds.shape != (len(time), 2) or not np.array_equal(
        time, bounds[:, 0] + (bounds[:, 1] - bounds[:, 0]) / 2
    ):
        raise ValueError("Require actual calendar midpoint estimates and their bounds")
    if not np.array_equal(bounds[1:, 0], bounds[:-1, 1]):
        raise ValueError("Missing or overlapping observation months")
    days = np.diff(time) / np.timedelta64(1, "D")
    if not np.all(days > 0):
        raise ValueError("Invalid observation times")
    lengths = (bounds[:, 1] - bounds[:, 0]) / np.timedelta64(1, "D")
    return days, lengths[:-1] / (lengths[:-1] + lengths[1:])


def align_monthly(x, left_weight):
    return left_weight[:, None] * x[:-1] + (1 - left_weight[:, None]) * x[1:]


def lift_operator(volume_weights, physical_volume):
    """Conserve represented overlap volume, not unobserved full model volumes."""
    covered = np.asarray(volume_weights.sum(0)).ravel()
    inverse = np.divide(1.0, covered, out=np.zeros_like(covered), where=covered > 0)
    p = diags(inverse) @ volume_weights.T
    complete = (covered > 0) & np.isclose(covered, physical_volume, rtol=2e-12, atol=0)
    return p.tocsr(), complete, covered


def strict_apply(operator, values):
    """Numerical placeholders do not become physical zeros or partial means."""
    x = np.asarray(values)
    denominator = np.asarray(operator.sum(1)).ravel()
    valid_weight = (operator @ np.isfinite(x).T).T
    result = (operator @ np.where(np.isfinite(x), x, 0).T).T
    valid = (denominator > 0) & np.isclose(
        valid_weight, denominator, rtol=2e-12, atol=0
    )
    return np.where(valid, result, np.nan)


def longer_intervals(values, days, span=3):
    starts = np.arange(0, len(days) - span + 1, span)
    result = []
    durations = []
    for start in starts:
        dt = days[start : start + span]
        result.append(
            np.sum(values[start : start + span] * dt[:, None], axis=0) / dt.sum()
        )
        durations.append(dt.sum())
    return np.array(result), np.array(durations), starts


def weighted_moments(values, days, area):
    if not np.isfinite(values).all():
        raise ValueError("Explicit complete support required")
    w = days / days.sum()
    a = area / area.sum()
    mean = w @ values
    variance = w @ ((values - mean) ** 2)
    regional = values @ a
    return {
        "signed_mean_K_day": float(mean @ a),
        "RMS_K_day": float(np.sqrt((w @ (values**2)) @ a)),
        "area_mean_local_variance_K2_day2": float(variance @ a),
        "regional_mean_variance_K2_day2": float(w @ ((regional - w @ regional) ** 2)),
    }


def residual(observed, terms):
    total = np.sum(terms, axis=0)
    r = observed - total
    valid = np.isfinite(observed) & np.isfinite(terms).all(axis=0)
    np.testing.assert_allclose(
        (total + r)[valid], observed[valid], atol=1e-15, rtol=2e-12
    )
    if not np.isnan(r[~valid]).all():
        raise ValueError("Unknown budget input must remain missing")
    return r
