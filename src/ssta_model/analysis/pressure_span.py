"""A05 pressure-only reconstruction: train-only temporal Grams, no ocean fit."""

from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.forcing.era5_source_kernels import (
    latitude_weights,
    monthly_anomalies,
    pressure_hpa,
)

from .expanded_forcing import fold_basis

MONTH = np.arange("1979-01", "2026-11", dtype="datetime64[M]")
K = (6, 12, 24, 36, 48, 72)
ALL = np.arange(len(MONTH))
FOLD = np.searchsorted(
    [1989, 1999, 2009, 2018],
    MONTH.astype("datetime64[Y]").astype(int) + 1970,
    side="right",
)
RAW = Path("data/raw/atmosphere")
check = np.testing.assert_allclose


def aligned(t):
    if not np.array_equal(np.asarray(t).astype("datetime64[M]"), MONTH):
        raise ValueError("Source calendar")


def scores(g, months, train, rank):
    pc, eig = fold_basis(g, months, train, rank)
    check(pc[train].T @ pc[train] / (len(train) - 1), np.eye(rank), atol=2e-11, rtol=0)
    return pc, eig


def blocks(raw, ds, h):
    start = 0 if h == "north" else 440
    aligned(raw.valid_time.values[-574:])
    np.testing.assert_array_equal(raw.longitude, ds.longitude)
    for j in range(0, 281, 24):
        end = min(j + 24, 281)
        f = raw.msl[-574:, start + j : start + end]
        rows = slice(281 - end, 281 - j)
        np.testing.assert_array_equal(f.latitude.values[::-1], ds.latitude.values[rows])
        x, cl = monthly_anomalies(pressure_hpa(f).values, np.arange(574) % 12 + 1)
        check(cl[:, ::-1], ds.monthly_climatology.values[:, rows], atol=1e-11, rtol=0)
        yield (
            rows,
            x[:, ::-1].reshape(574, -1),
            np.repeat(latitude_weights(f.latitude.values[::-1]), 1440),
        )


def pressure(h, basis, out):
    ds = xr.load_dataset(basis)
    aligned(ds.time)
    folds = xr.load_dataset(basis.with_name(h + "_fold_predictors.nc"))
    aligned(folds.time)
    np.testing.assert_array_equal(folds.test_fold, FOLD)
    g = np.zeros((574, 574))
    with xr.open_dataset(RAW / "era5_mslp_original.nc", cache=False) as raw:
        for _, x, w in blocks(raw, ds, h):
            y = x * w
            g += y @ y.T
        del y, x
        eig = np.linalg.eigvalsh(g / 573)[::-1]
        rank = int((eig > eig.sum() * 1e-12).sum())
        assert rank == 562
        pc, lam = scores(g, MONTH, ALL, 72)
        pc[:, :24] *= np.sign((pc[:, :24] * ds.standardized_pc.values).sum(0))
        check(pc[:, :24], ds.standardized_pc, atol=1e-10, rtol=0)
        check(lam[:24] / eig.sum(), ds.explained_variance_fraction, atol=1e-12, rtol=0)
        pc[:, :24] = ds.standardized_pc.values
        designs = []
        stability = []
        for i in range(5):
            tr = ALL[FOLD != i]
            z, d = scores(g, MONTH, tr, 72)
            ref = folds.projected_pc.values[i]
            z[:, :24] *= np.sign((z[:, :24] * ref).sum(0))
            check(z[:, :24], ref, atol=1e-10, rtol=0)
            designs.append(z)
            # Full vs training EOF cross-product in the original weighted spatial norm.
            cross = (pc.T @ g[:, tr] @ z[tr]) / (
                573 * (len(tr) - 1) * np.sqrt(lam[:, None] * d)
            )
            stability.append([np.sum(cross[:k, :k] ** 2) / k for k in K])
        print(h, "designs verified", flush=True)
        maps = np.zeros((7, 281, 1440))
        stats = np.zeros((7, 574, 5))
        for rows, x, w in blocks(raw, ds, h):
            beta = pc.T @ x / 573
            check(
                beta[:24] * w / np.sqrt(lam[:24, None]),
                ds.weighted_eof.values[:, rows].reshape(24, -1),
                atol=1e-10,
                rtol=0,
            )
            for i, k in enumerate((0, *K)):
                y = pc[:, :k] @ beta[:k] if k else x
                # zero-weight exact pole contributes to no pressure score
                maps[i, rows] = (np.mean((x - y if k else x) ** 2, axis=0)).reshape(
                    -1, 1440
                )
                stats[i, :, 0] += (y * y) @ (w * w)
                stats[i, :, 1] += (abs(y)) @ (w * w)
                stats[i, :, 2] += ((y - x) ** 2) @ (w * w)
                stats[i, :, 3] += ((y * y) * (abs(x) >= 15)) @ (w * w)
                diff = np.diff(y.reshape(574, -1, 1440), axis=2)
                stats[i, :, 4] += np.sum((diff**2).sum(2) * w[::1440] ** 2, axis=1)
    np.savez(
        out / (h + ".npz"),
        pc=pc,
        folds=designs,
        eigen=eig,
        rank=rank,
        stability=stability,
        maps=maps,
        stats=stats,
        lat=ds.latitude.values,
        lon=ds.longitude.values,
    )
