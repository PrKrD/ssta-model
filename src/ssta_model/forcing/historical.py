"""Prescribed historical forcing, independently reconstructed per hemisphere.

The reconstructed source is F'_turb in W/m²: turbulent-only historical-PC
forcing, distinct from Czaja's broader F' and separately applied Q'_Ek.
"""

import numpy as np


def reconstruct_month(pc, coefficient):
    """Sum ordered beta_k PC_k terms, without intercept or PC rescaling.

    Default loaders still validate labelled modes 1–12. This array kernel requires
    one PC vector and one (mode, latitude, longitude) coefficient array. Missing
    coefficients propagate only within their own cell.
    """
    pc = np.asarray(pc, dtype=np.float64)
    coefficient = np.asarray(coefficient, dtype=np.float64)
    if (
        pc.ndim != 1
        or not len(pc)
        or coefficient.ndim != 3
        or coefficient.shape[0] != len(pc)
    ):
        raise ValueError(
            "Expected matching PC shape (mode,) and coefficients (mode, lat, lon)"
        )
    if not np.isfinite(pc).all():
        raise ValueError("PCs must be finite")
    return np.einsum("k,kij->ij", pc, coefficient, optimize=False)
