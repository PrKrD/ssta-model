"""Common-support coefficient and fixed-state comparisons on A/O footprints."""

import sys

import numpy as np
import xarray as xr
from a09 import EXCHANGE, OBS, PLAN, D, read
from analyse_a04b import table
from analyse_a08 import geometry
from baseline_a09 import inputs

from ssta_model import argo_potential_temperature as rg
from ssta_model.analysis import donor_work as dw
from ssta_model.analysis.subsurface_anomaly import brackets


def strata(k, h):
    tau, atm, rel, total = dw.clocks(k, h, PLAN["gamma"])
    cls = np.digitize(tau, PLAN["classes"])
    groups = {f"tau{j}": (cls == j) & (k > 0) for j in range(7)}
    groups.update(
        no_incoming=k == 0, dominant=rel > 1, deep_rapid=(h >= 150) & (tau < 7)
    )
    return groups, (tau, atm, rel, total)


def coefficients(x, p, ok):
    with xr.open_dataset(rg.SOURCE_T, decode_times=False) as raw:
        depth = rg.pressure_depth(raw.PRESSURE.values, x["lat"])
    ids = p["row"]
    h = p["native_H"]
    w = rg.aggregate_quadrature(ids, p["overlap_area"], h, depth)
    v = np.zeros_like(w)
    for begin in range(0, len(ids), 20000):
        s = slice(begin, begin + 20000)
        i = ids[s]
        lo, hi, f, _, valid = brackets(depth[:, i], h[s])
        assert valid[ok[i] & (p["incoming"][s] > 0)].all()
        for level, q in [(lo, 1 - f), (hi, f)]:
            np.add.at(v, (level, i), q * p["incoming"][s])
    v[:, ok] /= x["incoming"][ok]
    return w[:, ok], v[:, ok]


def seasonal(t, b, k, d, w, months, north, winter):
    # Align local seasons by selecting each hemisphere's own months.
    mask = np.isin(months % 12, [11, 0, 1])[:, None] == north[None, :]
    if not winter:
        mask = ~mask
    mask &= np.isin(months % 12, [11, 0, 1, 5, 6, 7])[:, None]
    p = d[:, None] * w * mask
    z = -t * k
    e = z + k * b

    def avg(a):
        return (p * a).sum() / p.sum()

    i = mask[:-12] & mask[12:]

    def corr(x, y):
        a = x[:-12][i]
        c = y[12:][i]
        q = np.broadcast_to(w, i.shape)[i]
        a = a - np.average(a, weights=q)
        c = c - np.average(c, weights=q)
        return dw.ratio(q @ (a * c), np.sqrt((q @ (a * a)) * (q @ (c * c))))

    return dict(
        work0=avg(z * t),
        workB=avg(e * t),
        reinforce=avg(t * e > 0),
        rmsB=np.sqrt(avg(e * e)),
        TB=avg(t * b) - avg(t) * avg(b),
        B12=corr(b, b),
        T12=corr(t, t),
        BtoT12=corr(b, t),
    )


def run(bench):
    a, x, p, g, d, ok = inputs()
    w, v, groups, *_ = geometry()
    u = x["incoming"]
    h = x["depth"]
    k = u / v * 86400
    t = x["layer"]
    b = a.base_incoming_anomaly.values
    groups["SouthernOcean"] = x["lat"] <= -45
    tau, clocks = strata(k, h)
    for name in ["H_lt50", "H_50_150", "H_ge150", "fast", "slow", "front"]:
        for key, m in tau.items():
            groups[name + "_" + key] = groups[name] & m
    groups.update(tau)
    use = ok.copy()
    if bench:
        use[np.flatnonzero(use)[1000:]] = False
    overlap = dw.overlap(*coefficients(x, p, use))
    gain = np.abs(np.average(t[:, use] * b[:, use], axis=0, weights=d) * u[use])
    extreme = np.zeros_like(use)
    extreme[
        np.flatnonzero(use)[np.argsort(gain)[-int(np.ceil(len(gain) * 0.01)) :]]
    ] = True
    groups["top1"] = extreme
    months = np.arange(180)
    periods = {"all": months, "modern": months[48:]}
    for j in range(3):
        periods["block" + str(j)] = months[months // 60 == j]
        periods["omit" + str(j)] = months[months // 60 != j]
    records = []
    spectra = []
    lags = []
    seasons = []
    stats = []
    for group, mask in groups.items():
        i = mask & use
        if not i.any():
            continue
        if bench and group != "Global":
            continue
        j = i[use]
        for weight, ww in [("area", w), ("incoming", u), ("volume", v)]:
            q = ww[i]
            meta = dict(
                group=group,
                weight=weight,
                n=i.sum(),
                area=w[i].sum(),
                volume=v[i].sum(),
                Sv=u[i].sum() / 1e6,
                share=u[i].sum() / g["incoming"].sum(),
                meanH=np.average(h[i], weights=q),
                medianH=np.median(h[i]),
                topShare=gain[j].sum() / gain.sum(),
            )
            stats.append(
                dict(
                    **meta,
                    **{
                        key: np.average(val[j], weights=q)
                        for key, val in overlap.items()
                    },
                    **{
                        key: np.average(val[i], weights=q)
                        for key, val in zip(
                            ["tau", "atmosphere", "ratio", "combined"],
                            clocks,
                            strict=True,
                        )
                    },
                )
            )
            main = group in [
                "Global",
                "H_ge150",
                "fast",
                "front",
                "North",
                "South",
                "Q90",
            ] or group.startswith("tau")
            for donor, base in [
                ("base", b),
                ("below", a.below_incoming_anomaly.values),
                ("area_base", a.base_area_anomaly.values),
            ]:
                if donor != "base" and not main:
                    continue
                ii = i & np.isfinite(base).all(0)
                if not ii.any():
                    continue
                for period, ix in periods.items():
                    if period != "all" and (
                        donor != "base" or group not in ["Global", "H_ge150"]
                    ):
                        continue
                    for label, y in (
                        [(donor, base)]
                        if donor == "base"
                        else [(donor, base), (donor + "_matched", b)]
                    ):
                        tx = t[np.ix_(ix, ii)]
                        bx = y[np.ix_(ix, ii)]
                        z = dw.exchange(tx, bx, k[ii], d[ix], ww[ii])
                        if period.startswith("omit"):
                            z["lag1"] = dw.lag(
                                (bx - tx) * k[ii], (bx - tx) * k[ii], ww[ii], ix, 1
                            )[2]
                        if weight == "volume":
                            rhs = np.average((tx * (bx - tx)) @ u[ii], weights=d[ix])
                            dw.same(z["workB"] * v[ii].sum() / 86400, rhs)
                            z["integrated_m3_K2"] = rhs * d[ix].sum() * 86400
                        records.append(
                            dict(
                                **meta,
                                eligible=ii.sum(),
                                eligible_Sv=u[ii].sum() / 1e6,
                                eligible_area=w[ii].sum(),
                                period=period,
                                donor=label,
                                **z,
                            )
                        )
            if not main or weight == "volume":
                continue
            tx = t[:, i]
            bx = b[:, i]
            z = -k[i] * tx
            source = k[i] * bx
            e = z + source
            for winter in [True, False]:
                seasons.append(
                    dict(
                        **meta,
                        winter=winter,
                        **seasonal(tx, bx, k[i], d, q, months, x["lat"][i] > 0, winter),
                    )
                )
            for n in sorted(set(PLAN["lags"] + [-offset for offset in PLAN["lags"]])):
                row = dict(**meta, lag=n)
                for key, aa, bb in [
                    ("BT", bx, tx),
                    ("TT", tx, tx),
                    ("BB", bx, bx),
                    ("EE", e, e),
                ]:
                    row["samples"], row[key + "_cov"], row[key] = dw.lag(
                        aa, bb, q, months, n
                    )
                lags.append(row)
            for key, aa, bb in [
                ("T", tx, tx),
                ("B", bx, bx),
                ("TB", tx, bx),
                ("zero", z, z),
                ("mapped", e, e),
                ("source", source, source),
                ("cross", z, source),
                ("Tzero", tx, z),
                ("Tmapped", tx, e),
                ("Tsource", tx, source),
            ]:
                spectra.append(dict(**meta, term=key, **dw.bands(aa, bb, q)))
    print("work rows", len(records), records[0])
    if not bench:
        for name, rows in [
            ("work", records),
            ("cycles", spectra),
            ("lags", lags),
            ("season", seasons),
            ("overlap", stats),
        ]:
            table(D / (name + ".csv"), rows)
        with (D / "footprints.npz").open("xb") as f:
            np.savez_compressed(
                f,
                cell=x["cells"][ok],
                **overlap,
                **{
                    k: y[ok]
                    for k, y in zip(
                        ["tau", "atm", "ratio", "combined"], clocks, strict=True
                    )
                },
            )


def variable():
    a, x, _, _, d, _ = inputs()
    z = xr.load_dataset(EXCHANGE / "coeval_exchange.nc")
    wet = z.thermal_support.values.astype(bool)
    ids = np.searchsorted(x["cells"], z.cell.values[wet])
    np.testing.assert_array_equal(x["cells"][ids], z.cell.values[wet])
    with xr.open_dataset(OBS) as obs:
        layer = obs.theta_candidate.values.reshape(180, -1)[:, x["cells"][ids]]
    base = (
        a.base_area_anomaly.values[:, ids]
        + a.base_area_climatology.values[np.arange(180) % 12][:, ids]
    )
    c = base - layer
    rows = []
    for key in z.variant.values:
        flux = z.sel(variant=key).divergence.values[:, wet]
        u = np.maximum(flux, 0)
        k = u * 86400 / x["volume"][ids]
        parts = dw.calendar_product(k, c)
        anomaly = k * (a.base_area_anomaly.values[:, ids] - x["layer"][:, ids])
        for group, i in [
            ("all", np.ones(len(ids), bool)),
            ("deep", z.H.values[wet] >= 150),
        ]:
            w = d[:, None] * x["area"][ids[i]]

            def avg(y):
                return np.average(y[:, i], weights=w)

            row = dict(
                variant=key,
                group=group,
                n=i.sum(),
                jensen_Sv=(u[:, i].mean(0) - np.maximum(flux[:, i].mean(0), 0)).sum()
                / 1e6,
                switches=((u[:, i] > 0).any(0) & (u[:, i] == 0).any(0)).sum(),
            )
            for name, val in zip(
                ["mean_rate", "rate_anomaly", "product", "full", "anomaly_only"],
                [*parts, sum(parts), anomaly],
                strict=True,
            ):
                row[name] = np.sqrt(avg(val**2))
            for j, other in [(0, 1), (1, 2), (0, 2)]:
                row[f"cross{j}{other}"] = avg(parts[j] * parts[other])
            ref = read(EXCHANGE / "comparison_metrics.json")["regional"][group][
                str(key)
            ]["thermal"]
            for field, tag in [
                ("full", "variable_full_product_anomaly"),
                ("anomaly_only", "variable_anomaly_product"),
            ]:
                dw.same(row[field], ref[tag]["area"]["rms_K_day"])
            rows.append(row)
    table(D / "variable.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "variable":
        variable()
    else:
        run(sys.argv[1] == "bench")
