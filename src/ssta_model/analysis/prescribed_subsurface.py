"""Conservative mapping of observed incoming anomalies, with explicit fallback."""

import numpy as np


def incoming_allocation(coarse, area, coarse_area, up):
    """Existing coarse net incoming flux allocated uniformly per active area."""
    coarse, area = np.asarray(coarse), np.asarray(area, float)
    if np.any(area <= 0) or not np.isfinite(area).all():
        raise ValueError("Positive finite overlap areas required")
    if np.any(coarse_area[coarse] <= 0) or np.any(up < 0) or not np.isfinite(up).all():
        raise ValueError(
            "Known nonnegative applied inflow and positive cell area required"
        )
    return up[coarse] * area / coarse_area[coarse]


def map_incoming(coarse, allocated, anomaly, supported, volume, active):
    """M=sum(b*theta), f=M/V: uncovered inflow retains zero source, not zero data.

    supported identifies complete valid observational records, independently of
    b. Never divide by observed B to extend temperatures across uncovered B.
    """
    x = np.asarray(anomaly, float)
    if np.any(~np.isfinite(x[..., supported])):
        raise ValueError("Missing retained source values")
    weights = np.where(supported, allocated, 0)
    b = np.bincount(coarse, weights=weights, minlength=len(volume))
    values = np.where(supported, x, 0)
    if values.ndim == 1:
        values = values[None]
    m = np.stack(
        [
            np.bincount(coarse, weights=weights * a, minlength=len(volume))
            for a in values
        ]
    )
    tendency = np.full_like(m, np.nan)
    tendency[:, active] = m[:, active] / volume[active]
    np.testing.assert_allclose(
        m.sum(1), np.sum(values * weights, axis=1), rtol=2e-13, atol=1e-8
    )
    return m, tendency, b
