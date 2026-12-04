"""Array-only, explicitly supported base-temperature and exchange diagnostics."""

import numpy as np
from scipy.sparse import csr_matrix


def brackets(depths, depth):
    """Adjacent recorded levels only; exact samples allowed, no extrapolation.

    depths is level-by-column. The below-base sensitivity is the first recorded
    level strictly deeper than H, requiring the primary bracket as well.
    """
    z, h = np.asarray(depths, float), np.asarray(depth, float)
    if z.ndim != 2 or h.shape != z.shape[1:]:
        raise ValueError("Level/column geometry mismatch")
    if not np.isfinite(z).all() or not np.all(np.diff(z, axis=0) > 0):
        raise ValueError("Finite increasing recorded depths required")
    valid = np.isfinite(h) & (h >= z[0]) & (h <= z[-1])
    hi = np.sum(z < h[None], axis=0).clip(0, len(z) - 1)
    lo = np.maximum(hi - 1, 0)
    col = np.arange(len(h))
    exact = z[hi, col] == h
    lo = np.where(exact, hi, lo)
    den = z[hi, col] - z[lo, col]
    f = np.divide(h - z[lo, col], den, out=np.zeros_like(h), where=den > 0)
    below = np.sum(z <= h[None], axis=0)
    return lo, hi, f, below, valid


def extract_base(profile, bracket):
    """Conversion precedes interpolation; reject either missing bracket endpoint."""
    lo, hi, f, below, valid = bracket
    col = np.arange(len(lo))
    a, b = profile[lo, col], profile[hi, col]
    deeper = profile[np.minimum(below, len(profile) - 1), col]
    return extract_samples(a, b, deeper, f, below < len(profile), valid)


def extract_samples(a, b, deeper, fraction, has_deeper, bracket_valid):
    """Equivalent streamed extraction from converted adjacent recorded samples."""
    good = bracket_valid & np.isfinite(a) & np.isfinite(b)
    base = np.where(good, (1 - fraction) * a + fraction * b, np.nan)
    deeper = np.where(good & has_deeper, deeper, np.nan)
    return base, deeper


def overlap_operator(rows, weights, columns):
    """Retain absolute physical weights; missing support never renormalizes."""
    rows, weights = np.asarray(rows), np.asarray(weights, float)
    if (
        rows.shape != weights.shape
        or np.any(weights < 0)
        or not np.isfinite(weights).all()
    ):
        raise ValueError("Finite nonnegative contribution weights required")
    return csr_matrix(
        (weights, (rows, np.arange(len(rows)))), shape=(columns, len(rows))
    )


def aggregate_supported(operator, values, denominator):
    """One fixed denominator; reject a missing value carrying positive weight."""
    numerator = operator @ np.where(np.isfinite(values), values, 0)
    missing = operator @ (~np.isfinite(values)).astype(float)
    return np.divide(
        numerator,
        denominator,
        out=np.full_like(numerator, np.nan),
        where=(missing == 0) & (denominator > 0),
    )


def exchange_terms(base, layer, rate, rho=1025.0, cp=3990.0, volume=1.0):
    """rate=s^-1, tendencies=K/day; incoming heat rate=W, no time integration."""
    rate = np.asarray(rate, float)
    if np.any(~np.isfinite(rate)) or np.any(rate < 0):
        raise ValueError("Known nonnegative applied relaxation rate required")
    incoming = 86400 * rate * base
    zero = -86400 * rate * layer
    return {
        "incoming": incoming,
        "zero": zero,
        "nonzero": incoming + zero,
        "incoming_heat_W": rho * cp * volume * rate * base,
    }


def local_correlation(a, b):
    a, b = a - a.mean(0), b - b.mean(0)
    den = np.sqrt(np.mean(a * a, 0) * np.mean(b * b, 0))
    return np.divide(
        np.mean(a * b, 0), den, out=np.full_like(den, np.nan), where=den > 0
    )


def covariance(a, b):
    return np.mean((a - a.mean(0)) * (b - b.mean(0)), axis=0)
