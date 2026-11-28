"""Analytic and independently diagonalized transport benchmarks, not ocean data."""

import json
from time import perf_counter

import numpy as np
from scipy.special import erf

from ssta_model.physics.advection import TransportGrid

DAY = 86400.0


def ring(n):
    """Synthetic 32° periodic zonal box at 52.5°S; 128 cells give 0.25° spacing."""
    period = 360 * DAY
    area = (
        6371000.0**2
        * np.deg2rad(32 / n)
        * (np.sin(np.deg2rad(-52.375)) - np.sin(np.deg2rad(-52.625)))
    )
    volume = np.ones((1, n)) * area * 100
    flux = np.ones((1, n + 1)) * volume[0, 0] * n / period
    return TransportGrid(volume, flux, np.zeros((2, n)), True)


def profile(n, sharp=False):
    x = np.arange(n) * 2 * np.pi / n
    dx = 2 * np.pi / n
    if sharp:
        a = np.zeros(n)
        for k in [-1, 0, 1]:
            a += (
                np.maximum(
                    0,
                    np.minimum(x + dx / 2, 1.7 + 2 * np.pi * k)
                    - np.maximum(x - dx / 2, 0.7 + 2 * np.pi * k),
                )
                / dx
            )
    else:
        a = np.zeros(n)
        for k in [-1, 0, 1]:
            upper = (x + dx / 2 - 1.2 + 2 * np.pi * k) / (0.35 * np.sqrt(2))
            lower = (x - dx / 2 - 1.2 + 2 * np.pi * k) / (0.35 * np.sqrt(2))
            a += 0.35 * np.sqrt(np.pi / 2) * (erf(upper) - erf(lower)) / dx
    return a[None]


def metrics(t, reference, initial, seconds):
    n = t.size
    x = np.arange(n) * 2 * np.pi / n
    z = np.sum(t.ravel() * np.exp(1j * x))
    true = np.sum(reference.ravel() * np.exp(1j * x))
    parallel = 6371000 * np.cos(np.deg2rad(52.5)) * (32 / 360)
    amplitude = abs(z) / abs(true)
    return {
        "RMS_error": float(np.sqrt(np.mean((t - reference) ** 2))),
        "maximum_error": float(np.max(abs(t - reference))),
        "phase_error_degrees": float(np.angle(z / true) * 180 / np.pi * (32 / 360)),
        "phase_error_km": float(np.angle(z / true) * parallel / 1000),
        "peak_ratio": float(t.max() / reference.max()),
        "variance_ratio": float(np.var(t) / np.var(reference)),
        "equivalent_fundamental_diffusivity_m2_s": float(
            -np.log(amplitude) * parallel**2 / seconds
        ),
        "minimum": float(t.min()),
        "maximum": float(t.max()),
        "content_fractional_change": float((t.sum() - initial.sum()) / initial.sum()),
    }


def run_benchmarks(output):
    seconds = 360 * DAY
    result = {
        "gaussian": {},
        "sharp": {},
        "spatial_convergence": {},
        "temporal_convergence": {},
    }
    curves = {}
    for sharp in [False, True]:
        name = "sharp" if sharp else "gaussian"
        initial = profile(128, sharp)

        def boundary(t):
            return (np.zeros(1), np.zeros(1), np.zeros(128), np.zeros(128))

        for case, method, max_step, cfl in [
            ("A1", "explicit", None, 0.8),
            ("B1", "implicit", 30 * DAY, 0.8),
            ("B2", "implicit", DAY, 0.8),
            ("C1", "muscl", None, 0.25),
        ]:
            grid = ring(128)
            started = perf_counter()
            new, budget = grid.advance(
                initial, seconds, boundary, method, cfl=cfl, max_step=max_step
            )
            elapsed = perf_counter() - started
            result[name][case] = {
                **metrics(new, initial, initial, seconds),
                **budget,
                "seconds": elapsed,
                "matrix_nnz": int(grid.matrix.nnz),
                "factor_count": len(grid.factors),
                "setup_seconds": grid.setup_seconds,
                "max_linear_residual": grid.max_linear_residual,
            }
            curves[f"{name}_{case}"] = new.ravel()
        curves[f"{name}_analytic"] = initial.ravel()
    for n in [64, 128, 256]:
        initial = profile(n)
        grid = ring(n)

        def b(t):
            return (np.zeros(1), np.zeros(1), np.zeros(n), np.zeros(n))

        new, _ = grid.advance(initial, seconds, b, "muscl", cfl=0.25)
        result["spatial_convergence"][str(n)] = metrics(new, initial, initial, seconds)
    # Exact-in-time donor-cell spatial solution via Fourier eigenvalues. This
    # does not use our explicit integrator or implicit LU solver.
    n = 128
    initial = profile(n)
    eigen = (np.exp(-2j * np.pi * np.fft.fftfreq(n)) - 1) * n / seconds
    exact = np.fft.ifft(np.fft.fft(initial[0]) * np.exp(eigen * seconds)).real[None]

    def b(t):
        return (np.zeros(1), np.zeros(1), np.zeros(n), np.zeros(n))

    for method, days, cfl in [
        ("implicit", 30, 0.8),
        ("implicit", 1, 0.8),
        ("implicit", 0.5, 0.8),
        ("explicit", None, 0.8),
        ("explicit", None, 0.2),
        ("explicit", None, 0.05),
    ]:
        grid = ring(n)
        new, budget = grid.advance(
            initial,
            seconds,
            b,
            method,
            cfl=cfl,
            max_step=None if days is None else days * DAY,
        )
        key = f"{method}_{days if days is not None else cfl}"
        result["temporal_convergence"][key] = {
            "RMS_to_exact_semidiscrete": float(np.sqrt(np.mean((new - exact) ** 2))),
            **budget,
        }
    np.savez_compressed(
        output / "synthetic_profiles.npz", **curves, semidiscrete_exact=exact.ravel()
    )
    (output / "synthetic.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)
    )
    return result
