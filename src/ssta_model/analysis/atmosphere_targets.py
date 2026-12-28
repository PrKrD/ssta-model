"""A05: original rate targets through the frozen physical operator."""

from pathlib import Path

import numpy as np
import xarray as xr
from scipy import fft

from ssta_model import atmospheric_representation as e
from ssta_model.f72_historical_forcing import F72Source

from .forcing_representation import calendar_transform
from .pressure_span import ALL, FOLD, MONTH, RAW, aligned, check

ROOT = Path(".")
CP = 1025 * 3990
GAMMA = 16.072239642825945
SCALE = 86400 / CP
OVER = np.flatnonzero(
    (MONTH >= np.datetime64("2008-02")) & (MONTH <= np.datetime64("2013-01"))
)


def tendency(flux, h):
    if not np.all(np.isfinite(h) & (h > 0)):
        raise ValueError("Invalid depth")
    return flux * SCALE / h


def thermal(x, h):
    """Monthly end, periodic steady local response; x is K/day."""
    a = np.exp(-365.25 / 12 * GAMMA * SCALE / h)
    phase = np.exp(-2j * np.pi * fft.rfftfreq(len(x)))[:, None]
    return fft.irfft(
        fft.rfft(x, axis=0) * (1 - a) / (1 - a * phase) * (h / (SCALE * GAMMA)),
        n=len(x),
        axis=0,
    )


def climate(h):
    fields = []
    for f in [
        Path("data/processed/mslp_original") / f"{h}_turbulent.nc",
        *[
            RAW / "mslp_wind_stress_regression" / f"{h}_{k}ward.nc"
            for k in ("east", "north")
        ],
    ]:
        with xr.open_dataset(f) as d:
            fields.append(d.monthly_climatology.values)
    return np.array(fields)


def targets(h, ids, area):
    cfg = e.annual_config(ROOT)["inputs"]
    with np.load(Path(cfg["preview_cache"]) / (h + ".npz")) as file:
        mp = file["native_mapping"]
    with xr.open_dataset(
        f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
    ) as ds:
        active = ds.active.values.astype(bool)
        a = ds.area.values
        lat, lon = ds.latitude.values, ds.longitude.values
    with xr.open_dataset(Path(cfg["ekman_cache"]) / (h + "_native.nc")) as ek:
        wet = np.isfinite(ek.background_temperature.values)
        unit = np.ones(wet.shape)
        zero = np.zeros_like(unit)
        tx, ty = [
            e.transport_heating(
                *e.ekman_pumping(u, v, lat, lon, ocean=wet)[:2],
                ek.gradient_east.values,
                ek.gradient_north.values,
            )
            for u, v in [(unit, zero), (zero, unit)]
        ]
    supported = active & np.isfinite(tx) & np.isfinite(ty)
    np.testing.assert_array_equal(np.unique(mp[active]), ids)
    check(np.bincount(mp[active], a[active], minlength=101520)[ids], area, rtol=1e-13)
    cl = climate(h)
    y = np.full((2, 574, len(ids)), np.nan)
    native = np.zeros((2, 574))
    with xr.open_dataset(
        RAW / "era5_surface_flux_and_stress_original.nc", cache=False
    ) as raw:
        aligned(raw.valid_time)
        start = 0 if h == "north" else 440
        np.testing.assert_array_equal(raw.latitude[start : start + 281], lat)
        np.testing.assert_array_equal(raw.longitude, lon)
        for var, pid in zip(
            ["avg_slhtf", "avg_ishf", "avg_iews", "avg_inss"],
            [235034, 235033, 235041, 235042],
            strict=True,
        ):
            assert raw[var].attrs["GRIB_paramId"] == pid and raw[var].attrs[
                "units"
            ] == ("W m**-2" if pid < 235040 else "N m**-2")
        for j in range(0, 141, 32):
            rows = np.flatnonzero((mp[:, 0] // 720 >= j) & (mp[:, 0] // 720 < j + 32))
            r = slice(rows[0], rows[-1] + 1)
            s = slice(r.start + start, r.stop + start)
            for i in range(0, 1440, 240):
                col = slice(i, i + 240)
                ok = active[r, col]
                if not ok.any():
                    continue
                ix = np.unique(mp[r, col][ok])
                loc = np.searchsorted(ids, ix)
                op = e.block_operator(mp[r, col], a[r, col], ok, ix)
                vals = []
                for lnum, names in enumerate(
                    [["avg_slhtf", "avg_ishf"], ["avg_iews"], ["avg_inss"]]
                ):
                    v = sum(raw[name][:, s, col].values.astype(float) for name in names)
                    v -= cl[lnum, :, s, col][ALL % 12]
                    vals.append(v)
                ekman = e.fixed_gradient_heating(
                    vals[1], vals[2], tx[r, col], ty[r, col], supported[r, col]
                )
                for channel, tile in enumerate([vals[0], ekman]):
                    y[channel][:, loc] = e.apply(op, tile, ok)
                    native[channel] += np.sum(
                        np.where(ok, tile * a[r, col], 0.0), axis=(1, 2)
                    )
                del vals, ekman, tile, v
            print(h, "target", j, flush=True)
    assert np.isfinite(y).all()
    check(np.sum(y * area, axis=2), native, rtol=3e-11, atol=1)
    return y, native, int((active & ~supported).sum())


def cap(x, pole, v):
    if pole.any():
        x[..., pole] = np.average(x[..., pole], axis=-1, weights=v[pole])[..., None]


def historical(h, ids, y, pc, area, depth, pole, off):
    provider = e.original_pressure(ROOT, h)
    old = e.original_target(ROOT, h)
    active = np.zeros(101520, bool)
    active[ids] = True
    fpath = Path(e.DESTINATION) / f"{h}_recommended_basis.nc"
    f = F72Source(fpath, active.reshape(141, 720), off)
    with xr.open_dataset(fpath) as d:
        aligned(d.time)
        fc = d.historical_coordinate.values
    beta = np.stack(
        [a.reshape(24, -1)[:, ids] for a in (provider.turbulent, provider.ekman)]
    )
    check(provider.pcs[1:], pc[OVER, :24], rtol=0, atol=0)
    full = pc[:, :24].T @ y / 573
    check(full, beta, atol=1e-10, rtol=1e-10)
    err = float(abs(full - beta).max())
    for i, t in enumerate(OVER, 1):
        for src, expected in [
            (old(i), y[:, t]),
            (provider(i), pc[t, :24] @ beta),
            (f(i), fc[t] @ f.coefficients.transpose(1, 0, 2)),
        ]:
            value = np.stack([a.ravel()[ids] for a in src])
            check(value, expected, rtol=2e-12, atol=1e-10)
            check(
                tendency(value, depth),
                tendency(expected, depth),
                atol=3e-14,
                rtol=2e-12,
            )
            check(value.sum(0), expected.sum(0), rtol=2e-12, atol=1e-10)
    fb = tendency(f.coefficients.transpose(1, 0, 2), depth)
    cap(fb, pole, area * depth)
    y *= SCALE / depth
    cap(y, pole, area * depth)
    projected = sum(
        channel @ (pat * (area / area.sum())).T
        for channel, pat in zip(y, fb, strict=True)
    )
    check(projected, fc, rtol=3e-10, atol=1e-10)
    return fc, fb, err


def filtering(x, h, pc, fc, fb, op, rows):
    # Apply native H before the observation operator; block columns for memory.
    result = np.zeros((4, len(x), len(rows)))
    cv = np.zeros((3, len(x), len(rows)))
    for start in range(0, x.shape[1], 2048):
        sl = slice(start, start + 2048)
        a = op[:, sl].tocsr()
        subset = np.flatnonzero(np.diff(a.indptr))
        if not subset.size:
            continue
        mat = a[subset]
        z = x[:, sl]
        depth = h[sl]
        b = pc["pc"].T @ z / 573
        for i, q in enumerate(
            [z, pc["pc"][:, :24] @ b[:24], pc["pc"] @ b, fc @ fb[:, sl]]
        ):
            result[i][:, subset] += (mat @ thermal(q, depth).T).T
        for j, design in enumerate(pc["folds"]):
            train = ALL[FOLD != j]
            test = ALL[FOLD == j]
            centered = calendar_transform(MONTH, train) @ z
            b = design[train].T @ centered[train] / (len(train) - 1)
            for i, q in enumerate(
                [centered[test], design[test, :24] @ b[:24], design[test] @ b]
            ):
                cv[i][np.ix_(test, subset)] += (mat @ thermal(q, depth).T).T
    return result, cv


def process(h, pressure, out):
    geom, cells, weight, _, _, op = e.common_geometry(ROOT)
    off = 0 if h == "north" else 101520
    ids = np.flatnonzero(geom["active"][off : off + 101520])
    area, depth, lat = [geom[k][off + ids] for k in ["area", "depth", "lat"]]
    pole = abs(lat) == 90
    y, native, missing = targets(h, ids, area)
    pc = dict(np.load(pressure / (h + ".npz")))
    fc, fb, err = historical(h, ids, y, pc["pc"], area, depth, pole, off)
    print(h, "verified", err, flush=True)
    rows = np.flatnonzero((op[:, off + ids].sum(1).A1) > 0)
    op = op[rows][:, off + ids].tocsr()
    check(op.sum(1).A1, 1, rtol=1e-12)
    common = np.stack([(op @ q.T).T for q in y])
    fcommon = np.stack([(op @ b.T).T for b in fb])
    hd = depth.copy()
    if pole.any():
        hd[pole] = np.average(depth[pole], weights=area[pole])
    native_maps = np.zeros((4, 2, 3, len(ids)))
    heat = np.zeros((4, 2, 574))
    for start in range(0, len(ids), 2048):
        sl = slice(start, start + 2048)
        raw = y[:, :, sl]
        b = pc["pc"].T @ raw / 573
        for i, z in enumerate(
            [raw, pc["pc"][:, :24] @ b[:, :24], pc["pc"] @ b, fc @ fb[:, :, sl]]
        ):
            pair = np.concatenate([z, z.sum(0, keepdims=True)])
            native_maps[i, 0, :, sl] = np.mean(pair**2, axis=1)
            native_maps[i, 1, :, sl] = (
                native_maps[i, 0, :, sl] * (depth[sl] / SCALE) ** 2
            )
            heat[i] += np.sum(z * (area[sl] * depth[sl] / SCALE), axis=2)
    check(heat[0], native, atol=1, rtol=3e-11)
    total = y.sum(0)
    del y
    filtered, cv = filtering(total, hd, pc, fc, fb.sum(0), op, rows)
    cv_errors = np.array(
        [np.sum((cv[1:, FOLD == j] - cv[0, FOLD == j]) ** 2, axis=1) for j in range(5)]
    )
    cv_base = np.array([np.sum(cv[0, FOLD == j] ** 2, axis=0) for j in range(5)])
    np.savez(
        out / (h + ".npz"),
        rows=rows,
        common=common,
        fcommon=fcommon,
        fc=fc,
        filtered=filtered,
        cv_errors=cv_errors,
        cv_base=cv_base,
        area=area,
        ids=ids,
        depth=depth,
        native_maps=native_maps,
        heat=heat,
        unsupported=missing,
        beta_error=err,
    )
