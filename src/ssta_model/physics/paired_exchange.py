"""Fixed-volume net exchange from the actual packed horizontal transport graph.

This coarse net-exchange closure does not resolve cancelling native gross flows.
It neither estimates pumping independently nor changes the MUSCL face operator.
"""

import numpy as np

CLOSURE = "paired-coarse-face-net-exchange-v1; Bup=max(D,0); Bdown=max(-D,0); zero subsurface anomaly"


def paired_exchange(grid, area, depth):
    """Return supported monthly maps from exactly grid.divergence, including opens.

    D is outward horizontal m³/s; Su=-D/A is downward-positive m/s.
    Upward exchange Bup/mathcal_V is an implicit relaxation rate in s⁻¹.
    mathcal_V=A*H is scalar cell volume, not vector Ekman transport V_Ek.
    Missing cells remain NaN. Known zero land faces already contribute zero to D.
    """
    area, depth = np.asarray(area), np.asarray(depth)
    if area.shape != grid.shape or depth.shape != grid.shape:
        raise ValueError("Paired exchange geometry differs from horizontal transport")
    use = grid.active
    volume = (area * depth).ravel()[use]
    if not np.all(np.isfinite(volume) & (volume > 0)) or not np.allclose(
        volume, grid.volume, rtol=1e-14, atol=0
    ):
        raise ValueError("Paired horizontal and vertical volumes differ")
    d = grid.divergence
    if not np.isfinite(d).all():
        raise ValueError("Unsupported horizontal divergence")
    up, down = np.maximum(d, 0), np.maximum(-d, 0)
    np.testing.assert_array_equal(d, up - down)
    residual = float(d.sum() - grid.outward.sum())
    scale = max(float(abs(d).sum()), float(abs(grid.outward).sum()), 1.0)
    if abs(residual) / scale > 1e-12:
        raise ValueError("Paired open-boundary volume balance failed")
    result = {}
    for name, values in [
        ("divergence_m3_s", d),
        ("up_m3_s", up),
        ("down_m3_s", down),
        ("S_u", -d / area.ravel()[use]),
        ("lambda", up / volume),
    ]:
        field = np.full(grid.shape, np.nan)
        field.ravel()[use] = values
        result[name] = field
    supported = np.zeros(grid.shape, bool)
    supported.ravel()[use] = True
    boundary = np.zeros(grid.shape, bool)
    boundary.ravel()[use[grid.open_cell]] = True
    result.update(
        supported=supported,
        boundary_adjacent=boundary,
        volume_balance_residual_m3_s=residual,
    )
    return result


def temperature_forms(grid, tracer, face_tracer, subsurface=0.0):
    """Independent algebraic forms (K m³/s), for controlled verification.

    face_tracer is one shared reconstructed trace per face, including opens.
    Downward departures carry the local tracer and create no independent local
    sink in gradient form. Both forms require the same instantaneous state.
    """
    t, q = np.asarray(tracer), np.asarray(face_tracer)
    if t.shape != grid.volume.shape or q.shape != grid.flux.shape:
        raise ValueError("Tracer/face shape mismatch")
    flux = np.bincount(
        grid.left[grid.has_left],
        weights=grid.flux[grid.has_left] * q[grid.has_left],
        minlength=len(t),
    )
    flux -= np.bincount(
        grid.right[grid.has_right],
        weights=grid.flux[grid.has_right] * q[grid.has_right],
        minlength=len(t),
    )
    d = grid.divergence
    up, down = np.maximum(d, 0), np.maximum(-d, 0)
    gradient = -flux + d * t + up * (subsurface - t)
    conservative = -flux + up * subsurface - down * t
    return gradient, conservative
