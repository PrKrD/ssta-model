"""Explicit historical source access and signed factorial contrasts; no dynamics."""

import numpy as np


class MonthlyFields:
    """Sixty explicit monthly flux pairs, indexed by the existing runner 1..60."""

    def __init__(self, months, turbulent, ekman, active, identity):
        self.months = np.asarray(months).astype("datetime64[M]")
        self.fields = (np.asarray(turbulent), np.asarray(ekman))
        if len(self.months) != 60 or np.any(np.diff(self.months.astype(int)) != 1):
            raise ValueError("Sixty actual consecutive source months required")
        for field in self.fields:
            if (
                field.shape != (60, *active.shape)
                or not np.isfinite(field[:, active]).all()
                or not np.isnan(field[:, ~active]).all()
            ):
                raise ValueError(
                    "Exact finite active and missing inactive support required"
                )
        self.identity = identity

    def __call__(self, index):
        if not isinstance(index, (int, np.integer)) or not 1 <= index <= 60:
            raise ValueError("Runner source index must be1..60")
        return tuple(v[index - 1] for v in self.fields)


def fixed_gradient_heating(tx, ty, east_response, north_response, support):
    """Original linear stress-to-heating response; omitted native support is zero.

    Stress N/m² times original unit-stress response gives W/m². The response
    retains the original f cutoff, wet gradient and fixed background, not T(t).
    """
    return np.where(support, tx * east_response + ty * north_response, 0.0)


def contrasts(b0, b1, d0, d1):
    """Finite contrasts, not an additive causal variance attribution."""
    return {
        "atmosphere_without_subsurface": d0 - b0,
        "atmosphere_with_subsurface": d1 - b1,
        "subsurface_reconstructed": b1 - b0,
        "subsurface_unreconstructed": d1 - d0,
        "interaction": (d1 - d0) - (b1 - b0),
    }
