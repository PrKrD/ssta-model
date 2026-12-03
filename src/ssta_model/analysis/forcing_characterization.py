"""Bounded array statistics for prescribed heating; no regressions or dynamics."""

import numpy as np
from scipy.sparse import coo_matrix


def block_operator(mapping, area, active, coarse_ids):
    """Native area mean on exact retained model footprints, never partial refits."""
    ids = np.searchsorted(coarse_ids, mapping.ravel())
    use = active.ravel()
    assert np.all(coarse_ids[ids[use]] == mapping.ravel()[use])
    rows = ids[use]
    columns = np.flatnonzero(use)
    weights = area.ravel()[use]
    denominator = np.bincount(rows, weights=weights, minlength=len(coarse_ids))
    assert np.all(denominator > 0)
    return coo_matrix(
        (weights / denominator[rows], (rows, columns)),
        shape=(len(coarse_ids), mapping.size),
    ).tocsr()


def apply(operator, field, active):
    """Inactive NaNs are irrelevant; missing required target values are errors."""
    x = np.asarray(field, float).reshape(field.shape[0], -1)
    if not np.isfinite(x[:, active.ravel()]).all():
        raise ValueError("Missing required active target")
    return (operator @ np.where(active.ravel(), x, 0).T).T


def moments(target, reconstruction):
    """Population statistics; residual=target-reconstruction, signed covariance."""
    q = target - target.mean(axis=0)
    p = reconstruction - reconstruction.mean(axis=0)
    r = q - p
    vq, vp, vr = [np.mean(a * a, axis=0) for a in [q, p, r]]
    cov = np.mean(p * r, axis=0)
    error = vq - vp - vr - 2 * cov
    np.testing.assert_array_less(
        abs(error), 2e-12 * np.maximum(vq + vp + vr + 2 * abs(cov), 1)
    )
    corr = np.full_like(vq, np.nan)
    np.divide(
        np.mean(q * p, axis=0), np.sqrt(vq * vp), out=corr, where=(vq > 0) & (vp > 0)
    )
    return {
        "target_variance": vq,
        "reconstructed_variance": vp,
        "residual_variance": vr,
        "reconstruction_residual_covariance": cov,
        "correlation": corr,
        "variance_identity_error": error,
        "target_mean": target.mean(axis=0),
        "reconstructed_mean": reconstruction.mean(axis=0),
    }


def combined_moments(a, b):
    """Variance of a sum includes twice the signed cross-mechanism covariance."""
    x = a - a.mean(axis=0)
    y = b - b.mean(axis=0)
    covariance = np.mean(x * y, axis=0)
    variance = np.var(x + y, axis=0)
    np.testing.assert_allclose(
        variance,
        np.var(x, axis=0) + np.var(y, axis=0) + 2 * covariance,
        atol=2e-10,
        rtol=2e-12,
    )
    return covariance


def seasonal_prediction(pcs, coefficient, intercept, month):
    """Use each actual nested seasonal fit; coefficients cannot be truncated."""
    seasons = np.array([0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 0])[month.astype(int) % 12]
    out = np.empty((len(pcs), coefficient.shape[-1]))
    for season in range(4):
        use = seasons == season
        out[use] = (
            pcs[use, : coefficient.shape[1]] @ coefficient[season] + intercept[season]
        )
    return out


def shared_polar_tendency(values, area, depth, latitude):
    """Existing one-thermal-DOF cap projection, conserving prescribed heat input."""
    result = np.array(values, copy=True)
    for j in np.flatnonzero(abs(np.asarray(latitude)) == 90):
        use = (area[j] > 0) & np.isfinite(depth[j])
        if not use.any():
            continue
        result[j, use] = np.average(
            values[j, use], weights=area[j, use] * depth[j, use]
        )
    return result
