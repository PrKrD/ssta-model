"""Matched state and finite interval work diagnostics; no model advancement."""

import numpy as np
import xarray as xr

from .ecco_match import DT, FIELDS, Q, read
from .ecco_reconstruction import CUTS, require, save
from .ecco_statistics import (
    LAGS,
    PROCESSES,
    SEASONS,
    anomalies,
    block_counts,
    corr,
    cov,
    gate,
    indices,
    serial,
)

ALL = np.arange(60)
PAIRS = [
    ("B_mean", "Argo"),
    ("E_mean", "Argo"),
    ("B_mean", "E_mean"),
    ("B0", "Argo"),
    ("ECCO", "Argo"),
    ("B0", "ECCO"),
    ("B0", "control"),
    ("trapezoid", "Argo"),
    ("control", "Argo"),
    ("L0", "L_control"),
    ("L0", "B0"),
    ("L_control", "control"),
    ("L0", "Argo"),
    ("L0_long", "Argo_long"),
    ("L_control_long", "Argo_long"),
]


def prime(x, idx):
    return x - x[idx].reshape(-1, 12, x.shape[1]).mean(0)[ALL % 12]


def origin(idx, k, omit):
    left = idx[idx + k < 60]
    return left if omit is None else left[(left + k) // 12 != omit]


def effective(x, y, w):
    den = 1 + 2 * sum(corr(x[:-k], x[k:]) * corr(y[:-k], y[k:]) for k in range(1, 13))
    good = np.isfinite(den) & (den > 0)
    return dict(
        unstable=int((~good).sum()),
        N=float(np.average(len(x) / np.maximum(den[good], 1), weights=w[good]))
        if good.any()
        else None,
    )


def scales(x, a):
    return dict(
        local=(x, a), regional=(np.einsum("tc...,c->t...", x, a)[:, None], np.ones(1))
    )


def state_stats(x, idx, w, omit=None):
    v = x[idx]
    var = w @ v.var(0)
    out = dict(
        variance=var,
        sd=np.sqrt(var),
        annual=v.reshape(-1, 12, len(w)).mean(1) @ w,
        season=[w @ v[np.isin((idx + 1) % 12 + 1, g)].var(0) for g in SEASONS.values()],
    )
    for k in LAGS:
        origins = origin(idx, k, omit)
        out[f"r{k}"] = w @ corr(x[origins], x[origins + k])
        out[f"pairs{k}"] = len(origins)
        if omit is None:
            out[f"effective{k}"] = effective(x[origins], x[origins + k], w)
    return out


def pair(x, y, w, full=True):
    vx, vy = w @ x.var(0), w @ y.var(0)
    require(vy > 1e-20, "reference variance")
    out = dict(
        gap=vx - vy,
        fraction=(vx - vy) / vy,
        ratio=vx / vy,
        sd_ratio=np.sqrt(vx / vy),
        correlation=w @ corr(x, y),
        crmse=np.sqrt(w @ (x - y).var(0)),
    )
    if full:
        out["effective"] = effective(x, y, w)
    return out


def state_inputs(m, whole=False):
    data = {k: m[k].values for k in ("Argo", "B_mean", "E_mean")}
    data["trapezoid"] = (m.B0.values[:-1] + m.B0.values[1:]) / 2
    for k in ["B0", "control", "ECCO"]:
        data[k] = m[k].values[1:]
    if whole:
        for k in ("L0", "L_control"):
            data[k] = m[k].values[1:]
            data[k + "_long"] = m[k + "_long"].values
        data["Argo_long"] = m.Argo_long.values
    return data


def states(m, whole=False, omit=None):
    idx = ALL if omit is None else ALL[ALL // 12 != omit]
    a = m.area.values / m.area.values.sum()
    arrays = {
        k: scales(v if k.endswith("_long") else prime(v, idx), a)
        for k, v in state_inputs(m, whole).items()
    }
    output = {}
    for scale in ("local", "regional"):
        records = {}
        pairs = {}
        for name, levels in arrays.items():
            x, w = levels[scale]
            records[name] = state_stats(x, idx, w, omit)
            if scale == "local":
                records[name]["variance_map"] = x[idx].var(0)
                records[name]["coherence"] = (x[idx] @ w).var() / records[name][
                    "variance"
                ]
        for left, right in PAIRS:
            if left in arrays:
                x, w = arrays[left][scale]
                y = arrays[right][scale][0]
                pairs[left + "-" + right] = pair(x[idx], y[idx], w, omit is None)
        output[scale] = dict(states=records, pairs=pairs)
    return output


def views(data):
    for n, key in enumerate(CUTS):
        m = data.isel(cut=n)
        yield key, m, False
        yield key + "_whole", m.isel(cell=np.flatnonzero(data.complete.values)), True


def compare_states(out):
    d = xr.load_dataset(out / "matched.nc")
    response = {key: states(m, whole) for key, m, whole in views(d)}
    base = d.isel(cut=0)
    for omit in range(5):
        response[f"omit{omit}"] = states(base, False, omit)
    e = xr.load_dataset(Q / "native.nc", decode_timedelta=False)
    native = {}
    for key, v, a in [
        ("B_mean", d.B_native_mean.values, d.node_area.values),
        ("B0", d.B0_native.values[1:], d.node_area.values),
        ("ECCO", e["T"].values[1:, 0], e.area.values),
        ("E_mean", e.mean_theta.values[:, 0], e.area.values),
    ]:
        x = prime(v, ALL)
        rw = a * e.reference_h.values[0] if key.startswith("E") else a
        native[key] = dict(
            local=state_stats(x, ALL, a / a.sum()),
            regional=state_stats((x @ (rw / rw.sum()))[:, None], ALL, np.ones(1)),
        )
    response["native"] = native
    forcing = prime(d.B0_I.values[:, :, 4] / (DT[:, None] / 86400), ALL)
    for selection in ("all", "whole"):
        use = (
            d.complete.values.astype(bool)
            if selection == "whole"
            else np.ones(len(d.cell), bool)
        )
        a = d.area.values[use]
        a = a / a.sum()
        rec = {}
        for name in (
            ["B0", "control", "L0", "L_control"]
            if selection == "whole"
            else ["B0", "control"]
        ):
            x = prime(
                d[name].values[1:] if name.startswith("L") else d[name].values[1:, use],
                ALL,
            )
            rec[name] = {
                scale: w @ corr(y, scales(forcing[:, use], a)[scale][0])
                for scale, (y, w) in scales(x, a).items()
            }
        response["forcing_" + selection] = rec
    for key, m, whole in views(d):
        a = m.area.values
        response[key]["support"] = dict(
            count=len(a),
            area=a.sum(),
            full=m.full_area.values.sum(),
            model_volume=a @ m.model_H.values,
            ecco_volume=a @ m.ecco_H.values,
            depth_rms=np.sqrt(
                np.average((m.ecco_H.values - m.argo_H.values) ** 2, weights=a)
            ),
            model_depth_rms=np.sqrt(
                np.average((m.model_H.values - m.argo_H.values) ** 2, weights=a)
            ),
            depth_bias=np.average(m.ecco_H.values - m.argo_H.values, weights=a),
        )
    save(out / "states.json", serial(response))


def rate(num, den):
    return np.divide(
        num,
        den,
        out=np.full_like(np.asarray(num, float), np.nan),
        where=np.asarray(den) > 1e-18,
    )


def combined(v, e):
    adv = v[:, :, :2].sum(-1)
    if e:
        vertical = v[:, :, 3:5].sum(-1)
        diff = v[:, :, 2] + vertical
        groups = dict(
            advection=adv,
            vertical_diffusion=vertical,
            diffusion=diff,
            surface=v[:, :, 5:7].sum(-1),
            ocean=adv + diff,
        )
    else:
        groups = dict(
            transport=adv, surface=v[:, :, 4:6].sum(-1), ocean=v[:, :, :4].sum(-1)
        )
    return groups


def interaction(u, v, idx, w, omit):
    a, b = u[idx], v[idx]
    ans = dict(cov=w @ cov(a, b), correlation=w @ corr(a, b))
    for k in LAGS:
        origins = origin(idx, k, omit)
        ans[str(k)] = [
            w @ cov(u[origins], v[origins + k]),
            w @ cov(v[origins], u[origins + k]),
        ]
    if omit is None:
        ans["effective"] = effective(a, b, w)
    return ans


def process(x, j, q, idx, w, e, omit=None):
    names = PROCESSES if e else FIELDS + ["calendar"]
    groups = combined(j, e)
    v = np.concatenate([j, np.stack(list(groups.values()), -1)], -1)
    # Heat ledger has no temperature-only moving volume term.
    if e:
        q = np.insert(q, 8, 0.0, axis=-1)
    flux = np.concatenate([q, np.stack(list(combined(q, e).values()), -1)], -1)
    labels = names + list(groups)
    n = len(names)
    a = x[:-1][idx]
    b = x[1:][idx]
    mid = (a + b) / 2
    z = v[idx]
    days = DT[idx, None] / 86400
    work = mid[..., None] * z
    start = a[..., None] * z
    own = z * z / 2
    cross = z * (z[:, :, :n].sum(-1)[..., None] - z) / 2
    raw = z[:, :, :n]
    centred = raw - raw.mean(0)
    matrix = np.einsum("tcp,tcq,c->pq", centred, centred, w) / len(idx)
    delta = w @ (b - a).var(0)
    errors = dict(
        change=gate(b - a, raw.sum(-1), abs(raw).sum(-1)),
        work=gate(
            (b * b - a * a) / 2, work[:, :, :n].sum(-1), abs(work[:, :, :n]).sum(-1)
        ),
        decomposition=gate(
            work.mean(0),
            (start + own + cross).mean(0),
            (abs(start) + own + abs(cross)).mean(0),
        ),
        variance=gate(delta, matrix.sum(), abs(matrix).sum()),
    )

    def summary(use):
        result = {}
        for key, data in [
            ("K", z[use]),
            ("K_day", (z / days[..., None])[use]),
            ("W_m2", flux[idx][use]),
        ]:
            result[key] = dict(
                mean=w @ data.mean(0),
                abs=w @ abs(data).mean(0),
                rms=np.sqrt(w @ (data**2).mean(0)),
            )
        result["signed"] = w @ work[use].mean(0)
        result["surface_ocean_cov"] = w @ cov(
            groups["surface"][idx][use], groups["ocean"][idx][use]
        )
        return result

    den = w @ (days * mid**2).mean(0)
    initial = w @ (days * (a - a.mean(0)) ** 2).mean(0)
    require(min(den, initial) > 1e-18, "unstable work denominator")
    result = summary(slice(None))
    result.update(
        labels=labels,
        additive=n,
        errors=errors,
        delta_variance=delta,
        matrix=matrix,
        row_sums=matrix.sum(1),
        positive=w @ np.maximum(work, 0).mean(0),
        negative=w @ np.minimum(work, 0).mean(0),
        start_product=w @ start.mean(0),
        start_cov=w @ cov(a[..., None], z),
        self_term=w @ own.mean(0),
        cross=w @ cross.mean(0),
        exposure=den,
        initial_exposure=initial,
        rate=result["signed"] / den,
        positive_rate=(w @ np.maximum(work, 0).mean(0)) / den,
        negative_rate=(w @ np.minimum(work, 0).mean(0)) / den,
        start_rate=(w @ cov(a[..., None], z)) / initial,
        correction_bound=w @ abs(work[:, :, 7 if e else 6 : n]).sum(-1).mean(0),
        interaction=interaction(groups["surface"], groups["ocean"], idx, w, omit),
        cross_fraction=2 * result["surface_ocean_cov"] / delta,
        season={k: summary(np.isin((idx + 1) % 12 + 1, g)) for k, g in SEASONS.items()},
        annual={str(2008 + y): summary(idx // 12 == y) for y in np.unique(idx // 12)},
        map_rms=np.sqrt((z * z).mean(0)),
        map_heat_rms=np.sqrt((flux[idx] ** 2).mean(0)),
    )
    result["state_lags"] = {
        str(k): np.stack(
            [
                w @ cov(x[1:][origins, :, None], v[origins + k]),
                w @ cov(v[origins], x[1:][origins + k, :, None]),
            ]
        )
        for k in LAGS
        if len(origins := origin(idx, k, omit))
    }
    result["state_surface_cov"] = w @ cov(b, groups["surface"][idx])
    result["group_row_sums"] = w @ cov(z, (b - a)[..., None])
    result["group_covariance"] = np.einsum(
        "tcp,tcq,c->pq", z - z.mean(0), z - z.mean(0), w
    ) / len(idx)
    result["map_rate_rms"] = np.sqrt(((z / days[..., None]) ** 2).mean(0))
    result["map_work"] = work.mean(0)
    result["errors"]["rows"] = gate(
        result["group_row_sums"][:n], matrix.sum(1), abs(matrix).sum(1)
    )
    return result


def budgets(m, idx, equal=False):
    for name in ("ECCO", "B0", "control"):
        x, j, *_ = anomalies(m[name].values, m[name + "_I"].values, DT, idx, equal)
        c, q, *_ = anomalies(
            m[name + "_C"].values, m[name + "_C_I"].values, DT, idx, equal
        )
        gate(np.diff(c, axis=0), q.sum(-1), abs(q).sum(-1))
        yield name, x, j, q / DT[:, None, None]


def compare_process(m, omit=None, equal=False):
    a = m.area.values / m.area.values.sum()
    idx = ALL if omit is None else ALL[ALL // 12 != omit]
    result = {}
    for name, x, j, q in budgets(m, idx, equal):
        levels = {}
        for scale, (y, w) in scales(x, a).items():
            inc = scales(j, a)[scale][0]
            heat = scales(q, a)[scale][0]
            levels[scale] = process(y, inc, heat, idx, w, name == "ECCO", omit)
        result[name] = levels
    return result


def targets(x, j, idx, w, e):
    groups = combined(j, e)
    mid = ((x[:-1] + x[1:]) / 2)[idx]
    den = w @ (mid**2 * (DT[idx, None] / 86400)).mean(0)
    ans = {}
    bound = w @ abs(mid[..., None] * j[idx, :, 7 if e else 6 :]).sum(-1).mean(0)
    ans["bound"] = bound
    ans["bound_rate"] = rate(bound, den)
    if e:
        ans["vertical_work"] = w @ (mid * groups["vertical_diffusion"][idx]).mean(0)
    for name in ("ocean", "surface"):
        v = groups[name][idx]
        work = mid * v
        ans[name + "_rms"] = np.sqrt(w @ (v * v).mean(0))
        for k, r in [
            ("net", work),
            ("positive", work.clip(min=0)),
            ("negative", work.clip(max=0)),
        ]:
            value = w @ r.mean(0)
            ans[name + "_" + k] = value
            ans[name + "_" + k + "_rate"] = rate(value, den)
    ans["interaction"] = w @ cov(groups["surface"][idx], groups["ocean"][idx])
    ans["interaction_r"] = w @ corr(groups["surface"][idx], groups["ocean"][idx])
    for k in LAGS:
        origins = origin(idx, k, None)
        for group, other in [("surface", "ocean"), ("ocean", "surface")]:
            ans[f"{group}_leads{k}"] = (
                w @ cov(groups[group][origins], groups[other][origins + k])
                if len(origins)
                else np.nan
            )
    return ans


def draws(m):
    weights = m.area.values / m.area.values.sum()
    cache = {}
    summary = {}
    for width in (1, 2):
        counts = block_counts(width)
        for years in counts:
            if years in cache:
                continue
            idx = indices(years)
            data = state_inputs(m)
            variances = {
                k: scales(prime(v, idx)[idx], weights) for k, v in data.items()
            }
            terms = {}
            for name in ("ECCO", "B0"):
                x, j, *_ = anomalies(m[name].values, m[name + "_I"].values, DT, idx)
                terms[name] = {
                    scale: targets(
                        y, scales(j, weights)[scale][0], idx, w, name == "ECCO"
                    )
                    for scale, (y, w) in scales(x, weights).items()
                }
            row = {}
            for scale in ("local", "regional"):
                v = {
                    k: origins[scale][1] @ origins[scale][0].var(0)
                    for k, origins in variances.items()
                }
                record = {
                    left + "-" + right: v[left] - v[right]
                    for left, right in PAIRS
                    if left in v
                }
                record["closer"] = abs(record["B_mean-Argo"]) - abs(
                    record["E_mean-Argo"]
                )
                for key, val in terms["ECCO"][scale].items():
                    if key == "vertical_work":
                        record[key] = val
                        continue
                    other = terms["B0"][scale][key]
                    record["E_" + key] = val
                    record["B_" + key] = other
                    record["difference_" + key] = val - other
                for metric in (
                    "ocean_positive",
                    "ocean_negative_rate",
                    "ocean_net",
                    "ocean_net_rate",
                ):
                    k = "bound_rate" if metric.endswith("rate") else "bound"
                    record["margin_" + metric] = (
                        record["difference_" + metric]
                        - record["E_" + k]
                        - record["B_" + k]
                    )
                row[scale] = record
            cache[years] = row
        summary[str(width)] = {}
        for scale in ("local", "regional"):
            ranges = {}
            for key in cache[next(iter(counts))][scale]:
                vals = np.repeat(
                    [cache[y][scale][key] for y in counts], list(counts.values())
                )
                valid = vals[np.isfinite(vals)]
                ranges[key] = dict(
                    valid=len(valid), bounds=np.percentile(valid, [2.5, 97.5])
                )
            summary[str(width)][scale] = ranges
    return summary


def analyse(out):
    compare_states(out)
    d = xr.load_dataset(out / "matched.nc")
    base = d.isel(cut=0)
    proc = {key: compare_process(m) for key, m, _ in views(d)}
    proc["equal"] = compare_process(base, equal=True)
    for i in range(5):
        proc[f"omit{i}"] = compare_process(base, omit=i)
    save(out / "process.json", serial(proc))
    save(out / "blocks.json", serial(draws(base)))
    save(
        out / "whole_blocks.json",
        serial(draws(base.isel(cell=np.flatnonzero(base.complete.values)))),
    )
    x, j, *_ = anomalies(d.B0_native.values, d.B_native_I.values, DT, ALL)
    heat = d.node_H.values * 1025 * 3990
    q = j * heat[None, :, None] / DT[:, None, None]
    weights = d.node_area.values / d.node_area.values.sum()
    native = {"ECCO": read(Q / "statistics.json")["cuts"][CUTS[0]]["primary"]}
    native["B0"] = {
        scale: process(
            y, scales(j, weights)[scale][0], scales(q, weights)[scale][0], ALL, w, False
        )
        for scale, (y, w) in scales(x, weights).items()
    }
    save(out / "native.json", serial(native))
    result = xr.Dataset(
        coords={"cell": d.cell, "month": d.month, "boundary": d.boundary}
    )
    for name, x, j, q in budgets(base, ALL):
        labels = PROCESSES if name == "ECCO" else FIELDS + ["calendar"]
        result.coords[name + "_term"] = labels
        result.coords[name + "_heat_term"] = [k for k in labels if k != "moving_volume"]
        result[name + "_prime"] = (("boundary", "cell"), x, {"units": "K"})
        result[name + "_increment"] = (
            ("month", "cell", name + "_term"),
            j,
            {"units": "K"},
        )
        result[name + "_flux"] = (
            ("month", "cell", name + "_heat_term"),
            q,
            {"units": "W m-2"},
        )
    result.to_netcdf(out / "anomalies.nc")
