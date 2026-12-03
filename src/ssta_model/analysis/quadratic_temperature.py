"""Exact endpoint quadratic-temperature allocations, not variance production."""

import numpy as np


def quadratic_allocation(start, end, increments, residual, reference=0.0):
    """Unchanged increments around a fixed reference; closure residual explicit.

    Inputs are K, allocations K². First axis of increments identifies processes.
    The original saved-trajectory state identity tolerance is retained.
    """
    start, end = np.asarray(start, float), np.asarray(end, float)
    increments, residual = np.asarray(increments, float), np.asarray(residual, float)
    np.testing.assert_allclose(
        end - start - increments.sum(axis=0), residual, atol=2e-13, rtol=1e-5
    )
    midpoint = 0.5 * (end + start) - reference
    allocation = np.concatenate([increments, residual[None]], axis=0) * midpoint
    change = 0.5 * ((end - reference) ** 2 - (start - reference) ** 2)
    error = change - allocation.sum(axis=0)
    bound = 2e-13 * abs(midpoint) + 64 * np.finfo(float).eps * (
        abs(change)
        + abs(allocation).sum(axis=0)
        + (start - reference) ** 2
        + (end - reference) ** 2
        + 1
    )
    if np.any(abs(error) > bound):
        raise AssertionError("Endpoint quadratic allocation does not close")
    return allocation, change, error


def relaxation_days(
    depth, exchange_rate, rho=1025.0, cp=3990.0, gamma=16.072239642825945
):
    """Surface, applied exchange and descriptive combined local timescales.

    Missing positive exchange yields NaN exchange time, not a finite surrogate.
    These are prescribed rates, not a transport decorrelation-time model.
    """
    h, rate = np.asarray(depth, float), np.asarray(exchange_rate, float)
    if np.any(h <= 0) or np.any(rate < 0):
        raise ValueError("Positive H and nonnegative applied exchange required")
    surface = gamma / (rho * cp * h)
    exchange = np.full_like(h, np.nan)
    np.divide(1.0, rate * 86400, out=exchange, where=rate > 0)
    return surface, {
        "surface": 1 / (surface * 86400),
        "exchange": exchange,
        "combined": 1 / ((surface + rate) * 86400),
    }
