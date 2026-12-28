"""One-dimensional phase ensembles, with no numerical time integration."""

from itertools import product

import numpy as np
import xarray as xr
from a08 import PLAN, D, G
from analyse_a04b import table

from ssta_model.analysis.attenuation import EMPTY, ring
from ssta_model.analysis.transport_sampling import moments, wave


def gradients(km):
    dx = 6371 * np.pi / 360
    k = 2 * np.pi / km
    phase = np.arange(128)[:, None] * 2 * np.pi / 128 + np.arange(12) * dx * k
    x = np.cos(phase) * np.sinc(dx / km)
    exact = np.sin(phase) * k * np.sinc(dx / km)
    face = (np.cos(phase - k * dx / 2) - np.cos(phase + k * dx / 2)) / dx
    np.testing.assert_allclose(face, exact, atol=1e-14)
    grid = ring(x.shape, dx, 1)

    def mapped(y):
        return y[:, 4:8].reshape(128, 2, 2).mean(2)

    lift = np.repeat(x.reshape(128, 6, 2).mean(2), 2, axis=1)
    for name, y in [
        ("FV", face),
        ("centred", (np.roll(x, 1, 1) - np.roll(x, -1, 1)) / (2 * dx)),
        ("MUSCL", grid.rhs(x.ravel(), EMPTY)[0].reshape(x.shape)),
        ("lift", grid.rhs(lift.ravel(), EMPTY)[0].reshape(x.shape)),
    ]:
        a, b = mapped(exact), mapped(y)
        yield dict(
            km=km,
            method=name,
            gain=np.sum(a * b) / np.sum(a * a),
            relative=np.linalg.norm(a - b) / np.linalg.norm(a),
            footprint_gain=np.sinc(2 * dx / km),
        )


def main():
    z = xr.open_dataset(G / "mapped_observed_terms.nc")
    widths = np.diff(z.time_bounds.values, axis=1).ravel() / np.timedelta64(1, "D")
    gaps = np.diff(z.time.values) / np.timedelta64(1, "D")
    np.testing.assert_array_equal(gaps, (widths[1:] + widths[:-1]) / 2)
    rows = []
    for u, wavelength in product(PLAN["speeds"], PLAN["km"]):

        def add(kind, d, a, b, count):
            rows.append(
                dict(
                    speed=u,
                    km=wavelength,
                    kind=kind,
                    days=d,
                    left=a,
                    right=b,
                    count=count,
                    **wave(u, wavelength, d, a, b),
                )
            )

        for d in PLAN["days"]:
            add("point", d, 0, 0, 1)
            add("equal", d, d, d, 1)
        for (a, b), count in zip(
            *np.unique(
                np.column_stack([widths[:-1], widths[1:]]), axis=0, return_counts=True
            ),
            strict=True,
        ):
            add("calendar", (a + b) / 2, a, b, count)
    for c in [0.49999, 0.5, 0.50001, 1, 0.75, 1e-6]:
        add("limit", c * wavelength / (86.4 * u), 0, 0, 1)
    spatial = [r for km in PLAN["km"] for r in gradients(km)]
    table(D / "waves_verified.csv", rows)
    table(D / "gradient_verified.csv", spatial)
    p = np.arange(128)[:, None] * np.pi / 64
    t = np.cos(p)
    e = np.sin(p)
    table(
        D / "identification_verified.csv",
        [
            dict(control=k, **moments(y, x, np.ones(128), np.ones(1)))
            for k, y, x in [
                ("exact", t, t),
                ("compensated", t - 0.98 * t, t),
                ("amplitude", t, 3 * t),
                ("noisy", t, t + e),
                ("shared+", t + 2 * e, t + e),
                ("shared-", t - 2 * e, t + e),
            ]
        ],
    )
    print(len(rows), wave(0.1, 345.6, 30))


if __name__ == "__main__":
    main()
