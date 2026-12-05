"""Exact joint EOF projection and unit-consistent monthly spectral diagnostics."""

import numpy as np
from scipy.linalg import eigh, solve_triangular


def calendar_transform(months, training):
    months = np.asarray(months).astype("datetime64[M]")
    train = np.asarray(training, int)
    if np.any(np.diff(months.astype(int)) != 1) or len(np.unique(train)) != len(train):
        raise ValueError("Consecutive dates and unique training rows required")
    labels = months.astype(int) % 12
    c = np.eye(len(months))
    for month in range(12):
        rows = np.flatnonzero(labels == month)
        cols = train[labels[train] == month]
        if not len(cols):
            raise ValueError("Every training calendar month needs support")
        c[np.ix_(rows, cols)] -= 1 / len(cols)
    return c


def pressure_factors(pc, climate, training):
    x = np.asarray(pc, float)
    if not np.isfinite(x).all() or np.linalg.matrix_rank(x[training]) != x.shape[1]:
        raise ValueError("Finite full-rank original pressure design required")
    q, r = np.linalg.qr(x[training], mode="reduced")
    return x, solve_triangular(r, q.T @ climate[training])


def channel_grams(values, area, chunk=4096):
    """Return area-normalized turbulent, Ekman and signed cross time Grams."""
    y, a = np.asarray(values), np.asarray(area)
    if (
        y.ndim != 3
        or y.shape[0] != 2
        or a.shape != y.shape[2:]
        or np.any(a <= 0)
        or not np.isfinite(a).all()
        or not np.isfinite(y).all()
    ):
        raise ValueError(
            "Two finite channels and positive aligned physical weights required"
        )
    result = np.zeros((3, y.shape[1], y.shape[1]))
    for i in range(0, len(a), chunk):
        w = np.sqrt(a[i : i + chunk] / a.sum())
        t, e = y[:, :, i : i + chunk] * w
        result[0] += t @ t.T
        result[1] += e @ e.T
        result[2] += t @ e.T
    return result


def eof_factors(gram, input_map, training, modes):
    """Spatial EOFs through the exact time Gram; held-out rows never fit bases.

    right@Y gives the physical unit patterns; left gives observed-field
    projection coordinates. A rank-k reconstruction is left[:,:k]@right[:k]@Y.
    For PR, input_map is training-reference target minus original pressure fit.
    No mean/intercept is restored and held-out inputs are never recentered.
    """
    g = np.asarray(gram, float)
    z = np.asarray(input_map, float)
    b = z[training] - z[training].mean(0)
    sample = b @ g @ b.T
    sample = 0.5 * (sample + sample.T)
    eigen, u = eigh(sample)
    tolerance = len(g) * np.finfo(float).eps * max(float(eigen[-1]), 1e-300) * 32
    if eigen[0] < -tolerance:
        raise ValueError("Material negative joint covariance eigenvalue")
    rank = int(np.sum(eigen > tolerance))
    if modes > rank:
        raise ValueError("Requested rank exceeds training covariance rank")
    order = np.arange(len(eigen) - 1, len(eigen) - modes - 1, -1)
    sigma2 = eigen[order]
    right = (u[:, order].T @ b) / np.sqrt(sigma2)[:, None]
    left = z @ g @ right.T
    np.testing.assert_allclose(
        right @ g @ right.T, np.eye(modes), atol=3e-10, rtol=3e-10
    )
    centred = left[training] - left[training].mean(0)
    np.testing.assert_allclose(
        centred.T @ centred,
        np.diag(sigma2),
        atol=3e-10 * max(float(sigma2[0]), 1e-30),
        rtol=3e-10,
    )
    mean = z[training].mean(0)
    omitted = mean - (mean @ g @ right.T) @ right
    return (
        left,
        right,
        {
            "eigenvalues": sigma2 / len(training),
            "joint_training_variance": float(np.trace(sample) / len(training)),
            "training_rows": len(training),
            "rank": rank,
            "training_mean_squared_norm": float(mean @ g @ mean),
            "omitted_mean_squared_norm_at_max_rank": float(
                max(omitted @ g @ omitted, 0)
            ),
            "weighted_orthogonality_max_error": float(
                abs(right @ g @ right.T - np.eye(modes)).max()
            ),
        },
    )


def temporal_map(factors, rows, modes=None):
    left, right = factors
    n = right.shape[0] if modes is None else modes
    return left[rows, :n] @ right[:n]


def gram_metrics(gram, target_map, prediction_map, weighted_mean):
    """Local area-mean population moments; MSE retains training-reference bias."""
    t, p = target_map, prediction_map
    r = t - p
    tc, pc, rc = [x - x.mean(0) for x in [t, p, r]]

    def product(a, b):
        return float(np.sum((a @ gram) * b) / len(a))

    vt, vp, vr, cov = product(tc, tc), product(pc, pc), product(rc, rc), product(pc, rc)
    np.testing.assert_allclose(
        vt, vp + vr + 2 * cov, atol=3e-12 * max(vt + vp + vr, 1e-20), rtol=3e-10
    )
    return {
        "target_variance": vt,
        "reconstructed_variance": vp,
        "residual_variance": vr,
        "reconstruction_residual_covariance": cov,
        "MSE": product(r, r),
        "bias": float((p - t).mean(0) @ weighted_mean),
        "target_mean": float(t.mean(0) @ weighted_mean),
        "prediction_mean": float(p.mean(0) @ weighted_mean),
        "variance_retention": vp / vt if vt > 0 else None,
    }


def monthly_spectra(values, samples_per_year=12.0):
    """One-sided boxcar density; no linear detrend; units per cycles/year."""
    y = np.asarray(values, float)
    if y.ndim != 3 or y.shape[0] != 2 or not np.isfinite(y).all():
        raise ValueError("Two finite time/cell channels required")
    n = y.shape[1]
    f = np.fft.rfftfreq(n, d=1 / samples_per_year)
    transform = np.fft.rfft(y - y.mean(1, keepdims=True), axis=1)
    spectra, multiplier = transform_power(transform, n, samples_per_year)
    power, combined = spectra[:2], spectra[3]
    np.testing.assert_allclose(
        power.sum(1) * (samples_per_year / n),
        np.var(y, axis=1),
        atol=2e-13 * max(float(np.max(np.var(y, axis=1))), 1e-30),
        rtol=2e-12,
    )
    np.testing.assert_allclose(
        combined.sum(0) * (samples_per_year / n),
        np.var(y.sum(0), axis=0),
        atol=2e-13 * max(float(np.max(np.var(y.sum(0), axis=0))), 1e-30),
        rtol=2e-12,
    )
    return f, spectra, transform, multiplier


def transform_power(transform, n, samples_per_year=12.0):
    """Exact shared normalization for time FFTs and low-rank factor FFTs."""
    if (
        transform.ndim != 3
        or transform.shape[:2] != (2, n // 2 + 1)
        or not np.isfinite(transform).all()
    ):
        raise ValueError("Aligned finite two-channel rFFT required")
    multiplier = np.full(transform.shape[1], 2.0 / (n * samples_per_year))
    multiplier[0] /= 2
    if n % 2 == 0:
        multiplier[-1] /= 2
    power = abs(transform) ** 2 * multiplier[None, :, None]
    cross = (transform[0] * transform[1].conj()).real * multiplier[:, None]
    combined = power.sum(0) + 2 * cross
    return np.concatenate([power, cross[None], combined[None]], axis=0), multiplier


def band_masks(frequency):
    f = np.asarray(frequency)
    return {
        "longer_7yr_plus": (f > 0) & (f < 1 / 7),
        "interannual_1_to_7yr": (f >= 1 / 7) & (f <= 1),
        "subannual": (f > 1) & (f <= 6),
    }


def slab_gain(frequency, depth, exchange=None):
    """Complex gain in days for source K/day, angular frequency radians/day."""
    h = np.asarray(depth, float)
    if np.any(h <= 0) or not np.isfinite(h).all():
        raise ValueError("Positive finite H required")
    rate = 86400 * 16.072239642825945 / (1025 * 3990 * h)
    if exchange is not None:
        e = np.asarray(exchange, float)
        if e.shape != h.shape or np.any(e < 0) or not np.isfinite(e).all():
            raise ValueError("Finite nonnegative applied exchange rates required")
        rate = rate + 86400 * e
    omega = 2 * np.pi * np.asarray(frequency) / 365.25
    return 1 / (rate[None] + 1j * omega[:, None])
