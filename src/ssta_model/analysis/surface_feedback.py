"""Array-only diagnostics; feedback assumption and temperature statistics differ."""

import numpy as np


def exchange_comparisons(q, sst, predicted_q, predicted_sst, gamma):
    """Same observed-Q target for exchange comparisons; SST is diagnostic input."""
    adjusted = q + gamma * sst
    predicted_adjusted = predicted_q + gamma * predicted_sst
    return {
        "raw": (q, predicted_q),
        "adjusted": (adjusted, predicted_adjusted),
        "exchange_adjusted": (q, predicted_adjusted - gamma * sst),
        "exchange_raw_subtract_feedback": (q, predicted_q - gamma * sst),
    }


def relationship(sst, layer, gamma):
    """Local centred paired moments; slope SST-on-layer is descriptive, not causal."""
    sst, layer = np.asarray(sst, float), np.asarray(layer, float)
    if sst.shape != layer.shape or sst.ndim != 2 or len(sst) < 3:
        raise ValueError("Require identical time-by-cell samples")
    if not np.isfinite(sst).all() or not np.isfinite(layer).all():
        raise ValueError("Require symmetric finite support")
    s, t = sst - sst.mean(0), layer - layer.mean(0)
    vs, vt, cov = np.mean(s * s, 0), np.mean(t * t, 0), np.mean(s * t, 0)

    def divide(a, b):
        return np.divide(a, b, out=np.full_like(vs, np.nan), where=b > 0)

    slope = divide(cov, vt)
    difference = np.mean((s - t) ** 2, 0)
    residual = np.maximum(vs - divide(cov * cov, vt), 0)
    return {
        "sst_variance_K2": vs,
        "layer_variance_K2": vt,
        "correlation": divide(cov, np.sqrt(vs * vt)),
        "variance_ratio": divide(vs, vt),
        "SST_minus_layer_variance_K2": difference,
        "slope_SST_on_layer": slope,
        "SST_on_layer_residual_variance_K2": residual,
        "descriptive_gamma_times_slope_W_m2_K": gamma * slope,
        "gamma_times_SST_minus_layer_variance_W2_m4": gamma**2 * difference,
    }
