"""Blocked lag designs and pooled/partial constrained memory least squares."""

import numpy as np
from scipy.linalg import solve_triangular


def eligible_history(months, selected):
    """T(t-1), mean(T(t-6)...T(t-12)); never cross excluded/gapped months."""
    months = np.asarray(months).astype("datetime64[M]")
    selected = np.asarray(selected, bool)
    if selected.shape != months.shape or len(np.unique(months)) != len(months):
        raise ValueError("Unique aligned monthly dates required")
    target, recent, long = [], [], []
    for i in range(12, len(months)):
        history = np.arange(i - 12, i + 1)
        if selected[history].all() and np.all(
            np.diff(months[history].astype(int)) == 1
        ):
            target.append(i)
            recent.append(i - 1)
            long.append(np.arange(i - 12, i - 5))
    return (
        np.array(target, int),
        np.array(recent, int),
        np.array(long, int).reshape(-1, 7),
    )


def history_values(temperature, design):
    _, recent, long = design
    return np.stack([temperature[recent], temperature[long].mean(1)], axis=-1)


def triangle_least_squares(gram, rhs):
    """Exact convex two-variable QP on the closed unit simplex.

    The global optimum lies in the stationary interior or on one of three
    edges. Each edge is minimized as a bounded one-dimensional LS problem.
    This enumerates constrained optima; it does not clip an unconstrained fit.
    """
    g, c = np.asarray(gram, float), np.asarray(rhs, float)
    if (
        g.shape != (2, 2)
        or c.shape != (2,)
        or not np.isfinite(g).all()
        or not np.isfinite(c).all()
    ):
        raise ValueError("Finite2x2 Gram and2-vector RHS required")
    np.testing.assert_allclose(g, g.T, rtol=1e-13, atol=1e-13)
    scale = max(float(np.trace(g)), 1e-300)
    if np.linalg.eigvalsh(g).min() < -1e-12 * scale:
        raise ValueError("Least-squares Gram is not positive semidefinite")
    g, c = g / scale, c / scale
    unconstrained = np.linalg.lstsq(g, c, rcond=None)[0]
    candidates = []
    if np.all(unconstrained >= 0) and unconstrained.sum() <= 1:
        candidates.append(unconstrained)
    for origin, direction in [
        (np.array([0.0, 0.0]), np.array([1.0, 0.0])),
        (np.array([0.0, 0.0]), np.array([0.0, 1.0])),
        (np.array([0.0, 1.0]), np.array([1.0, -1.0])),
    ]:
        denominator = float(direction @ g @ direction)
        numerator = float(direction @ (c - g @ origin))
        position = (
            min(max(numerator / denominator, 0.0), 1.0)
            if denominator > 0
            else float(numerator > 0)
        )
        candidates.append(origin + position * direction)
    costs = [float(a @ g @ a - 2 * c @ a) for a in candidates]
    return candidates[int(np.argmin(costs))]


def pooled_fit(target, history, area, bins, *, pc=None, north=None, constrained=False):
    """Joint local-PC/pooled-H memory fit through origin, physical-area WLS.

    All arrays passed here are training rows only. Temporal QR removes the PC
    nuisance coefficients per hemisphere/cell; constant local area weights
    cancel in each local projection but remain in the pooled normal equations.
    """
    y, h, a, group = map(np.asarray, [target, history, area, bins])
    if (
        y.ndim != 2
        or h.shape != (*y.shape, 2)
        or a.shape != y.shape[1:]
        or group.shape != a.shape
    ):
        raise ValueError("Aligned time/cell/history and area/bin arrays required")
    if (
        not np.isfinite(y).all()
        or not np.isfinite(h).all()
        or not np.isfinite(a).all()
        or np.any(a <= 0)
    ):
        raise ValueError("Finite symmetric target/history and positive area required")
    residual_y, residual_h = y.copy(), h.copy()
    factors = {}
    if pc is not None:
        for hemi in [True, False]:
            use = np.asarray(north) == hemi
            x = np.asarray(pc[hemi])
            if x.shape[0] != len(y) or np.linalg.matrix_rank(x) != x.shape[1]:
                raise ValueError("Full-rank aligned supplied PC design required")
            q, r = np.linalg.qr(x, mode="reduced")
            factors[hemi] = (q, r)
            residual_y[:, use] -= q @ (q.T @ y[:, use])
            for lag in range(2):
                residual_h[:, use, lag] -= q @ (q.T @ h[:, use, lag])
    coefficients, diagnostics = [], []
    for k in range(3):
        use = group == k
        if not use.any():
            raise ValueError("Every predefined H bin needs training support")
        x, yy, weight = residual_h[:, use], residual_y[:, use], a[use]
        gram = np.einsum("tci,tcj,c->ij", x, x, weight)
        rhs = np.einsum("tci,tc,c->i", x, yy, weight)
        unconstrained = np.linalg.lstsq(gram, rhs, rcond=None)[0]
        coef = triangle_least_squares(gram, rhs) if constrained else unconstrained
        coefficients.append(coef)
        diagnostics.append(
            {
                "H_bin": k,
                "area_m2": float(weight.sum()),
                "target_months": len(y),
                "cells": int(use.sum()),
                "gram": gram,
                "rhs": rhs,
                "rank": int(np.linalg.matrix_rank(gram)),
                "condition": float(np.linalg.cond(gram))
                if np.isfinite(np.linalg.cond(gram))
                else None,
                "unconstrained": unconstrained,
                "fitted": coef,
                "sum": float(coef.sum()),
            }
        )
    coefficients = np.array(coefficients)
    beta = None
    if pc is not None:
        beta = np.zeros((next(iter(pc.values())).shape[1], y.shape[1]))
        adjusted = y - np.sum(h * coefficients[group][None], axis=-1)
        for hemi, (q, r) in factors.items():
            use = np.asarray(north) == hemi
            beta[:, use] = solve_triangular(r, q.T @ adjusted[:, use])
    return coefficients, beta, diagnostics


def predict(pc, history, bins, north, coefficients=None, beta=None):
    result = np.zeros(history.shape[:2])
    if coefficients is not None:
        result += np.sum(history * coefficients[bins][None], axis=-1)
    if beta is not None:
        for hemi in [True, False]:
            use = north == hemi
            result[:, use] += pc[hemi] @ beta[:, use]
    return result


def weighted_errors(prediction, target, area, rate, volume, incoming):
    """Same finite targets; distinguish K², tendency units and spatial weights."""
    if (
        prediction.shape != target.shape
        or not np.isfinite(prediction).all()
        or not np.isfinite(target).all()
    ):
        raise ValueError("Finite identical prediction/target support required")
    error = prediction - target
    mse = np.mean(error**2, 0)
    target_var, predicted_var = np.var(target, axis=0), np.var(prediction, axis=0)
    return {
        "temperature_MSE_K2": float(np.average(mse, weights=area)),
        "temperature_bias_K": float(np.average(error.mean(0), weights=area)),
        "mean_absolute_local_bias_K": float(
            np.average(abs(error.mean(0)), weights=area)
        ),
        "tendency_MSE_K2_day2": float(
            np.average(mse * (86400 * rate) ** 2, weights=area)
        ),
        "tendency_bias_K_day": float(
            np.average(error.mean(0) * 86400 * rate, weights=area)
        ),
        "incoming_transport_weighted_temperature_MSE_K2": float(
            np.average(mse, weights=incoming)
        ),
        "volume_weighted_temperature_MSE_K2": float(np.average(mse, weights=volume)),
        "target_local_variance_K2": float(np.average(target_var, weights=area)),
        "predicted_local_variance_K2": float(np.average(predicted_var, weights=area)),
        "variance_retention": float(
            np.average(predicted_var, weights=area)
            / np.average(target_var, weights=area)
        )
        if np.average(target_var, weights=area) > 0
        else None,
    }
