"""Model-grid inventory, fixed endpoints and exact G applied-source comparison."""

import sys
from pathlib import Path

import numpy as np
import xarray as xr
from a08 import G
from a09 import EXCHANGE, RAW, B, D, read
from analyse_a04b import table
from analyse_a08 import geometry
from baseline_a09 import SOURCE, inputs
from observed_a09 import strata

from ssta_model.analysis import donor_work as dw
from ssta_model.analysis.long_reference import fronts
from ssta_model.analysis.observed_heat_budget import align_monthly
from ssta_model.analysis.transport_sampling import boxes, moments
from ssta_model.analysis.unreconstructed_response import common_geometry, load_states
from ssta_model.effective_surface_exchange import masks_for


def inventory():
    a, x, p, g, d, ok = inputs()
    s = xr.load_dataset(SOURCE)
    active = g["active"]
    area, h, y, lon = [g[k][active] for k in ["area", "depth", "lat", "lon"]]
    lon = (lon + 180) % 360 - 180
    v = area * h
    u = g["incoming"][active]
    k = 86400 * u / v
    obs = s.observed_incoming.values[active]
    missing = s.fallback_incoming.values[active]
    dw.same(obs + missing, u)
    status = dw.coverage(u, obs)
    groups = masks_for(y, lon, h) | fronts(y, lon)
    tau, (ex, atm, rel, total) = strata(k, h)
    speed = np.concatenate(
        [
            xr.load_dataset(
                EXCHANGE / f"E3_{hem}_exchange.nc"
            ).geostrophic_speed_m_s.values.ravel()
            for hem in ["north", "south"]
        ]
    )[active]
    groups.update(tau)
    groups.update(
        slow=speed < 0.05,
        fast=speed >= 0.2,
        SouthernOcean=y <= -45,
        open=g["open_adjacent"][active],
        interior=g["distance"][active] >= 100,
        Q3=(y >= 48) & (y <= 56) & (lon >= -45) & (lon <= -30),
    )
    groups.update({key: status == key for key in ["full", "partial", "absent"]})
    for key in ["H_lt50", "H_50_150", "H_ge150", "slow", "fast"]:
        for tag, i in tau.items():
            groups[key + "_" + tag] = groups[key] & i
    records = []
    for key, i in groups.items():
        if not i.any():
            continue
        row = dict(
            group=key,
            cells=i.sum(),
            area=area[i].sum(),
            volume=v[i].sum(),
            Sv=u[i].sum() / 1e6,
            share=u[i].sum() / u.sum(),
            observed=obs[i].sum() / 1e6,
            fallback=missing[i].sum() / 1e6,
            coverage=dw.ratio(obs[i].sum(), u[i].sum()),
            medianH=np.median(h[i]),
            meanH=np.average(h[i], weights=area[i]),
            tau_atm=np.average(atm[i], weights=area[i]),
            combined=np.average(total[i], weights=area[i]),
            median_exchange=np.median(ex[i]),
            ratio=np.average(rel[i], weights=area[i]),
            missing_1K_rms=np.sqrt(
                np.average((86400 * missing[i] / v[i]) ** 2, weights=area[i])
            ),
        )
        for name, w in [("area", area), ("volume", v), ("incoming", u)]:
            row[name + "_dominant"] = dw.ratio(w[i & (rel > 1)].sum(), w[i].sum())
        for label in ["full", "partial", "absent", "none"]:
            j = i & (status == label)
            row[label + "_cells"] = j.sum()
            row[label + "_Sv"] = u[j].sum() / 1e6
        records.append(row)
    table(D / "coverage.csv", records)
    with (D / "geography.npz").open("xb") as f:
        np.savez_compressed(
            f,
            lat=y,
            lon=lon,
            days=ex,
            atmosphere=atm,
            combined=total,
            ratio=rel,
            Sv=u / 1e6,
            fallback=missing / 1e6,
        )
    rates = 86400 * s.prescribed_tendency.values[:, active]
    dw.same(rates * v, s.incoming_anomaly_transport.values[:, active] * 86400)
    days = d[49:109]
    output = []
    for case, folder in [("B0", B), ("B1", B), ("D0", RAW), ("D1", RAW)]:
        state, _ = load_states(Path("."), str(folder), case, g)
        for key in [
            "Global",
            "full",
            "partial",
            "absent",
            "H_lt50",
            "H_50_150",
            "H_ge150",
            "fast",
            "slow",
            "North",
            "South",
            *[f"tau{i}" for i in range(7)],
        ]:
            i = groups[key] & (u > 0)
            if not i.any():
                continue
            t = state[:, np.flatnonzero(active)[i]]
            source = rates[:, i]
            # Exact piecewise-constant donor times a linearly sampled state;
            # trapezoid the half-square at both ends, not its mean-state square.
            mid = (t[1:] + t[:-1]) / 2
            sq = (t[1:] ** 2 + t[:-1] ** 2) / 2
            for label, w in [("area", area), ("volume", v), ("incoming", u)]:

                def avg(z):
                    return np.average(np.average(z, axis=0, weights=days), weights=w[i])

                zero = -avg(k[i] * sq)
                gain = avg(mid * source)
                mapped = avg(
                    (
                        (source - k[i] * t[1:]) * t[1:]
                        + (source - k[i] * t[:-1]) * t[:-1]
                    )
                    / 2
                )
                dw.same(mapped, zero + gain)
                output.append(
                    dict(
                        case=case,
                        group=key,
                        n=i.sum(),
                        weight=label,
                        work0=zero,
                        workB=mapped,
                        gain=gain,
                        rms0=np.sqrt(avg(sq * k[i] ** 2)),
                        rmsB=np.sqrt(
                            avg(
                                (
                                    (source - k[i] * t[1:]) ** 2
                                    + (source - k[i] * t[:-1]) ** 2
                                )
                                / 2
                            )
                        ),
                        reinforce=avg(
                            (
                                (t[1:] * (source - k[i] * t[1:]) > 0).astype(float)
                                + (t[:-1] * (source - k[i] * t[:-1]) > 0)
                            )
                            / 2
                        ),
                    )
                )
        del state
        print(case, len(output))
    table(D / "model_work.csv", output)


def budget():
    g, cells, w, groups, W, op = common_geometry(Path("."))
    z = xr.load_dataset(SOURCE)
    a, x, p, _, d, _ = inputs()
    np.testing.assert_array_equal(z.time, a.time.values[49:109])
    y = op @ np.where(g["active"], z.prescribed_tendency.values * 86400, 0).T
    ds = xr.open_dataset(G / "residual_products.nc")
    ix = slice(49, 108)
    days = ds.interval_days.values[ix]
    dw.same(days, (d[49:108] + d[50:109]) / 2)
    src = align_monthly(y.T, d[49:108] / (2 * days))
    ok = ds.primary_support.values.astype(bool)
    r = ds.B.values[ix]
    t = ds.term_advection.values[ix] + ds.term_exchange.values[ix]
    required = r + t
    dw.same((required - (t + src))[:, ok], (r - src)[:, ok])
    _, _, _, wet, _, labels = geometry()
    # Map the actual sink coefficient on a constant test tracer.
    rate = op @ g["exchange"] * 86400
    masks, _ = strata(rate, x["depth"])
    rows = []
    for j in [0, 1]:
        for n in [1, 2, 4, 8]:
            if j and n == 1:
                continue
            _, m, total = boxes(
                labels[j][n.bit_length() - 1], ok if n == 1 else ok & wet, n, w
            )
            for name, flag in (groups | masks).items():
                i = (m @ flag.astype(float)) > 1 - 1e-10
                if not i.any():
                    continue
                q = m[i]
                target = (q @ required.T).T
                change = (q @ src.T).T
                old = (q @ r.T).T
                p = days / days.sum()
                cov = (p @ ((old - p @ old) * (change - p @ change))) @ (
                    total[i] / total[i].sum()
                )
                for key, b in [("zero", t), ("applied", t + src)]:
                    result = moments(target, (q @ b.T).T, days, total[i])
                    if n == 1 and name == "Global":
                        field = (
                            "B_same59_intervals"
                            if key == "zero"
                            else "B_plus_actual_applied60_source"
                        )
                        dw.same(
                            result["rms"],
                            read(G / "actual_applied60_comparison.json")[name][field][
                                "RMS_K_day"
                            ],
                        )
                    rows.append(
                        dict(
                            group=name,
                            scale=n,
                            shift=j,
                            source=key,
                            covR0source=cov,
                            **result,
                        )
                    )
    table(D / "budget.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "budget":
        budget()
    else:
        inventory()
