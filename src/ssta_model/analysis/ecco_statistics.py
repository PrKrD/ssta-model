"""Finite-interval Q1 conventions. Arrays: time, cell, [process]."""

from collections import Counter
from itertools import product

import numpy as np
import xarray as xr

from .ecco_reconstruction import CUTS, HEAT, RHO_CP, VOL, require, save

PROCESSES = HEAT + ["moving_volume", "calendar"]
LAGS = (1, 3, 6, 12)
SEASONS = {"DJF": [12, 1, 2], "MAM": [3, 4, 5], "JJA": [6, 7, 8], "SON": [9, 10, 11]}


def gate(lhs, rhs, scale):
    err = np.max(abs(lhs - rhs) / np.maximum(1, scale))
    require(err <= 1e-10, ("identity", err))
    return float(err)


def anomalies(state, inc, dt, idx, equal=False):
    """Refit on completed endpoints; evaluate intact original pairs even for bootstrap."""
    b = state[1:][idx].reshape(-1, 12, *state.shape[1:]).mean(0)
    phase = np.arange(len(dt)) % 12
    x = state - b[(np.arange(len(state)) - 1) % 12]
    base = inc[idx].reshape(-1, 12, *inc.shape[1:]).mean(0)
    duration = dt[idx].reshape(-1, 12).mean(0)
    if not equal:
        base = base / duration[:, None, None]
    fitted = base[phase] if equal else base[phase] * dt[:, None, None]
    cal = fitted.sum(-1) - (b - np.roll(b, 1, axis=0))[phase]
    j = np.concatenate([inc - fitted, cal[..., None]], axis=-1)
    return x, j, b, base


def raw(ds):
    dt = ds.seconds.values
    c = np.stack([ds[k].values for k in HEAT], -1) * dt[:, None, None]
    h = np.stack([ds[k].values for k in VOL], -1) * dt[:, None, None]
    thick = ds.h.values
    mid = (thick[1:] + thick[:-1]) / 2
    t = ds.T.values
    move = -(t[1:] + t[:-1]) / 2 * np.diff(thick, axis=0) / mid
    return {
        "C": c,
        "h": h,
        "T": np.concatenate([c / (RHO_CP * mid[..., None]), move[..., None]], -1),
    }


def ledger(ds, idx, equal=False):
    dt = ds.seconds.values
    errors = {}
    out = xr.Dataset(
        coords={
            "month": ds.month.values,
            "boundary": ds.boundary.values,
            "cell": ds.cell.values,
            "forcing_month": [*range(2, 13), 1],
            "end_month": [*range(3, 13), 1, 2],
        }
    )
    for key, inc in raw(ds).items():
        state = ds[key].values
        x, j, b, base = anomalies(state, inc, dt, idx, equal)
        errors[key] = gate(np.diff(x, axis=0), j.sum(-1), abs(j).sum(-1))
        dim = key + "_process"
        labels = {"C": HEAT, "T": PROCESSES[:-1], "h": VOL}[key]
        out.coords[dim] = labels + ["calendar"]
        unit = {"T": "K", "C": "J m-2", "h": "m"}[key]
        out[key + "_prime"] = (("boundary", "cell"), x, {"units": unit})
        out[key + "_clim"] = (("end_month", "cell"), b, {"units": unit})
        out[key + "_J"] = (("month", "cell", dim), j, {"units": unit})
        out[key + "_fit"] = (
            ("forcing_month", "cell", key + "_raw"),
            base,
            {"units": unit if equal else unit + " s-1"},
        )
        out.coords[key + "_raw"] = labels
    mean = ds.mean_theta.values
    clim = mean[idx].reshape(-1, 12, mean.shape[1]).mean(0)
    out["mean_theta_prime"] = (
        ("month", "cell"),
        mean - clim[np.arange(len(mean)) % 12],
        {"units": "K"},
    )
    out["mean_theta_clim"] = (("forcing_month", "cell"), clim, {"units": "degree_C"})
    return out, errors


def centre(a):
    return a - a.mean(0)


def cov(a, b):
    return (centre(a) * centre(b)).mean(0)


def corr(a, b):
    scale = a.std(0) * b.std(0)
    return np.divide(
        cov(a, b), scale, out=np.full_like(scale, np.nan), where=scale > 1e-24
    )


def block_counts(width):
    counts = Counter()
    for starts in product(range(5), repeat=(5 + width - 1) // width):
        years = [(s + j) % 5 for s in starts for j in range(width)][:5]
        counts[tuple(sorted(years))] += 1
    return counts


def indices(years):
    return (12 * np.array(years)[:, None] + np.arange(12)).ravel()


def metrics(x, j, dt, idx, weights, full=True, omit=None):
    """Area-average local statistics (or a single regional series)."""

    def avg(a):
        return np.tensordot(weights, a, axes=1)

    a = x[:-1][idx]
    b = x[1:][idx]
    v = j[idx]
    mid = (a + b) / 2
    work = mid[..., None] * v
    raw_cross = np.einsum("tcp,tcq->cpq", v, v) / len(idx)
    z = centre(v)
    matrix = np.einsum("tcp,tcq->cpq", z, z) / len(idx)
    initial = (a[..., None] * v).mean(0)
    own = np.diagonal(raw_cross, axis1=1, axis2=2) / 2
    cross = raw_cross.sum(-1) / 2 - own
    signed = work.mean(0)
    ocean = v[:, :, :5].sum(-1)
    air = v[:, :, 5:7].sum(-1)
    adv = v[:, :, :2].sum(-1)
    diff = v[:, :, 2:5].sum(-1)
    ans = dict(
        variance=avg(b.var(0)),
        std_rms=np.sqrt(avg(b.var(0))),
        delta_variance=avg((b - a).var(0)),
        increment_rms=np.sqrt(avg((v * v).mean(0))),
        rate_rms=np.sqrt(avg(((v / dt[idx, None, None]) ** 2).mean(0))),
        signed=avg(signed),
        positive=avg(np.maximum(work, 0).mean(0)),
        negative=avg(np.minimum(work, 0).mean(0)),
        start_cov=avg(cov(a[..., None], v)),
        start_product=avg(initial),
        self_term=avg(own),
        cross_term=avg(cross),
        covariance=avg(matrix),
        second_moment=avg(raw_cross),
        row_sums=avg(matrix.sum(-1)),
        surface_ocean_cov=avg(cov(air, ocean)),
        adv_diff_cov=avg(cov(adv, diff)),
    )
    for k, s in dict(surface=air, ocean=ocean, adv=adv, diff=diff).items():
        ans[k + "_rms"] = np.sqrt(avg((s * s).mean(0)))
        ans[k + "_signed"] = avg((s * mid).mean(0))
    if full:
        errors = {}
        errors["half_square"] = gate(
            (b * b - a * a) / 2, work.sum(-1), abs(work).sum(-1)
        )
        mu = b.mean(0)
        centred = (mid - mu)[..., None] * v
        errors["centred"] = gate(
            ((b - mu) ** 2 - (a - mu) ** 2) / 2, centred.sum(-1), abs(centred).sum(-1)
        )
        errors["increment"] = gate(b - a, v.sum(-1), abs(v).sum(-1))
        errors["decomposition"] = gate(
            signed, initial + own + cross, abs(initial) + own + abs(cross)
        )
        errors["covariance"] = gate(
            (b - a).var(0), matrix.sum((1, 2)), abs(matrix).sum((1, 2))
        )
        ans["errors"] = errors
    for lag in LAGS:
        origin = idx[idx + lag < len(dt)]
        if omit is not None:
            origin = origin[(origin + lag) // 12 != omit]
        tag = f"lag{lag}_"
        if not len(origin):
            for k in ("persistence", "state_leads", "increment_leads"):
                ans[tag + k] = (
                    np.full(j.shape[-1], np.nan) if k != "persistence" else np.nan
                )
            continue
        left, right = x[1:][origin], x[1:][origin + lag]
        ans[tag + "persistence"] = avg(corr(left, right))
        ans[tag + "state_leads"] = avg(cov(left[..., None], j[origin + lag]))
        ans[tag + "increment_leads"] = avg(cov(j[origin], right[..., None]))
        if full:
            ans[tag + "pairs"] = len(origin)
            if omit is not None:
                continue
            den = 1 + 2 * sum(
                corr(left[:-k], left[k:]) * corr(right[:-k], right[k:])
                for k in range(1, 13)
                if len(left) > k + 1
            )
            valid = np.isfinite(den) & (den > 0)
            ans[tag + "unstable"] = int((~valid).sum())
            ans[tag + "neff"] = (
                float(
                    np.average(
                        len(left) / np.maximum(1, den[valid]), weights=weights[valid]
                    )
                )
                if valid.any()
                else None
            )
    return ans


def regional(x, j, volume):
    return (
        np.average(x, axis=1, weights=volume)[:, None],
        np.average(j, axis=1, weights=volume)[:, None, :],
        np.ones(1),
    )


def serial(data):
    if isinstance(data, dict):
        return {k: serial(v) for k, v in data.items()}
    if isinstance(data, (np.ndarray, np.generic)):
        return data.tolist()
    return data


def details(x, j, dt, idx, weights, omit=None):
    ans = metrics(x, j, dt, idx, weights, omit=omit)
    months = (idx + 1) % 12 + 1
    for name, groups in [
        ("season", SEASONS),
        ("calendar_month", {str(i): [i] for i in range(1, 13)}),
    ]:
        ans[name] = {}
        for label, group in groups.items():
            n = idx[np.isin(months, group)]
            v = j[n]
            b = x[1:][n]
            work = (b + x[n])[..., None] * v / 2
            ans[name][label] = dict(
                variance=weights @ b.var(0),
                increment_rms=np.sqrt(weights @ (v**2).mean(0)),
                rate_rms=np.sqrt(weights @ ((v / dt[n, None, None]) ** 2).mean(0)),
                signed=weights @ work.mean(0),
            )
    annual = x[1:][idx].reshape(-1, 12, len(weights)).mean(1)
    ans["annual_means"] = annual @ weights
    ans["annual_variance"] = weights @ annual.var(0)
    return ans


def resample(ds, area, volume):
    dt = ds.seconds.values
    state = ds.T.values
    inc = raw(ds)["T"]
    cache = {}
    summary = {}
    for width in (1, 2):
        draws = block_counts(width)
        for years in draws:
            if years in cache:
                continue
            idx = indices(years)
            x, j, _, _ = anomalies(state, inc, dt, idx)
            rx, rj, rw = regional(x, j, volume)
            cache[years] = {
                "local": metrics(x, j, dt, idx, area, False),
                "regional": metrics(rx, rj, dt, idx, rw, False),
            }
        result = {}
        for scale in ("local", "regional"):
            result[scale] = {}
            for key in cache[next(iter(draws))][scale]:
                vals = np.repeat(
                    np.array([cache[y][scale][key] for y in draws]),
                    list(draws.values()),
                    axis=0,
                )
                valid = np.isfinite(vals)
                require(valid.any(axis=0).all(), key)
                result[scale][key] = dict(
                    bounds=np.nanpercentile(vals, [2.5, 97.5], axis=0),
                    valid=valid.sum(0),
                )
        summary[str(width)] = dict(ordered=sum(draws.values()), **result)
    return summary


def analyse(out):
    import time

    start = time.monotonic()
    with xr.open_dataset(out / "native.nc", decode_timedelta=False) as src:
        data = src.load()
    area = data.area.values / data.area.values.sum()
    result = dict(
        processes=PROCESSES,
        cuts={},
        units="K, s; variance/work K2; rate K/s; population moments",
    )
    for n, key in enumerate(CUTS):
        ds = data.isel(cut=n, drop=True)
        volume = area * ds.reference_h.values
        volume /= volume.sum()
        dt = ds.seconds.values
        stats = {}
        for omit in [None, *range(5)]:
            for equal in [False, True] if omit is None else [False]:
                label = (
                    "equal"
                    if equal
                    else "primary"
                    if omit is None
                    else f"omit_{2008 + omit}"
                )
                idx = indices([y for y in range(5) if y != omit])
                led, errs = ledger(ds, idx, equal)
                x, j = led.T_prime.values, led.T_J.values
                rx, rj, rw = regional(x, j, volume)
                stats[label] = dict(
                    errors=errs,
                    local=details(x, j, dt, idx, area, omit),
                    regional=details(rx, rj, dt, idx, rw, omit),
                )
                if omit in (None, 0):
                    led["T_work"] = (
                        ("month", "cell", "T_process"),
                        (x[1:] + x[:-1])[..., None] * j / 2,
                        {"units": "K2"},
                    )
                    led["T_work_rate"] = (
                        ("month", "cell", "T_process"),
                        led.T_work.values / dt[:, None, None],
                        {"units": "K2 s-1"},
                    )
                    led["T_rate"] = (
                        ("month", "cell", "T_process"),
                        j / dt[:, None, None],
                        {"units": "K s-1"},
                    )
                    led["T_regional"] = ("boundary", rx[:, 0], {"units": "K"})
                    led["J_regional"] = (
                        ("month", "T_process"),
                        rj[:, 0],
                        {"units": "K"},
                    )
                    led["C_flux_prime"] = (
                        ("month", "cell", "C_process"),
                        led.C_J.values / dt[:, None, None],
                        {"units": "W m-2"},
                    )
                    led.attrs.update(cut=key, centering=label)
                    led.isel(
                        month=slice(idx[0], None), boundary=slice(idx[0], None)
                    ).to_netcdf(out / f"{key}_{label}.nc")
        stats["blocks"] = resample(ds, area, volume)
        result["cuts"][key] = stats
        print("Statistics", key, flush=True)
    result["seconds"] = time.monotonic() - start
    save(out / "statistics.json", serial(result))
