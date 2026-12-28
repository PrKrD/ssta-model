"""Fixed-mask spatial, temporal and operator contrasts for F06."""

import sys
import time
from pathlib import Path

import a03
import numpy as np
import xarray as xr
from a08 import PLAN, D, G, check, checksum
from analyse_a04b import table

from ssta_model.analysis import transport_sampling as s
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.data.model_inputs import EARTH_RADIUS_M


def geometry():
    _, cells, w, groups, W, _ = common_geometry(Path("."))
    z = xr.open_dataset(a03.GRID)
    lat, lon = z.latitude.values, z.longitude.values
    h = z.H_m.values
    vol = w * h
    check(vol, np.asarray(W.sum(1)).ravel(), rtol=1e-12)
    full = (
        2
        * EARTH_RADIUS_M**2
        * np.deg2rad(1)
        * np.sin(np.deg2rad(0.5))
        * np.cos(np.deg2rad(lat))
    )
    wet = w >= 0.9999 * full
    a = Path("runs/a03/primary")
    for k in ["Gulf_Stream", "Extension", "Kuroshio", "Agulhas", "Q90"]:
        p = np.load(a / (("B_" if k != "Q90" else "") + k + "_0.npz"))
        groups[k] = np.isin(lat * 1000 + lon, p["lat"] * 1000 + p["lon"])
        check(groups[k].sum(), len(p["lat"]))
    speed = z.speed_m_s.values
    rate = z["applied_coarse_obduction_rate_s-1"].values
    groups.update(
        fast=speed >= 0.2,
        slow=speed < 0.05,
        rapid=rate > 1 / (30 * 86400),
        slower=rate <= 1 / (30 * 86400),
    )
    grad = xr.open_dataset(
        G / "mean_flow_and_gradient_regimes.nc"
    ).observed_layer_mean_gradient_K_m.values
    i = np.flatnonzero(np.isfinite(grad))
    i = i[np.argsort(grad[i])]
    groups["front"] = (
        grad >= grad[i[np.searchsorted(np.cumsum(w[i]), 0.75 * w[i].sum())]]
    )
    o = xr.open_dataset(a03.OVER)
    values = np.zeros((7, len(w)))
    for j, key in enumerate(["north", "south"]):
        z = xr.open_dataset(
            f"data/processed/cnes_cls22_candidate/supplied_{key}_native.nc"
        )
        use = (
            (o.hemisphere.values == j)
            & np.isin(o.argo_cell.values, cells)
            & (o.overlap_area.values > 0)
        )
        idx = np.searchsorted(cells, o.argo_cell.values[use])
        ids = o.native_flat_index.values[use]
        v = o.overlap_volume.values[use]
        ar = o.overlap_area.values[use]
        u, b = [(z["M_total_" + k].values / z.H.values).ravel()[ids] for k in "xy"]
        mag = np.hypot(u, b)
        for row, x in enumerate(
            [
                v * u,
                v * b,
                v * mag,
                ar * mag,
                v * mag**2,
                v * s.crossing(u, b, lat[idx], 1, 1),
                v,
            ]
        ):
            values[row] += np.bincount(idx, x, minlength=len(w))
    check(values[-1], vol, rtol=1e-10)
    values /= np.array([vol, vol, vol, w, vol, vol, vol])
    known = np.isfinite(speed)
    check(values[2, known], speed[known], rtol=1e-10)
    labels = [np.load(a / f"B_Global_{j}.npz")["labels"] for j in [0, 1]]
    return w, vol, groups, wet, values, labels


def windows(n):
    start = np.arange(180 - n)
    yield "all", start
    for j in range(3):
        yield f"block{j}", start[(start >= 60 * j) & (start + n < 60 * (j + 1))]
        yield f"omit{j}", start[(start + n < 60 * j) | (start >= 60 * (j + 1))]
    yield "modern", start[start >= 48]
    for j, k in enumerate(["DJF", "MAM", "JJA", "SON"]):
        yield k, start[((start + 1) % 12) // 3 == j]
    if n > 1:
        yield "disjoint", start[::n]


def main(mode):
    assert (
        checksum(D / "declaration.json")
        == "812b581b59eaa1bfe9a9b98793872b2ee6ede3b52cf272fd1e17f102af564a4b"
    )
    z = xr.open_dataset(G / "residual_products.nc")
    ok = z.primary_support.values.astype(bool)
    w, v, groups, wet, speed, labels = geometry()
    days = z.interval_days.values
    start = time.perf_counter()
    rows = []
    inventory = []
    cross = []
    spec = []

    def record(meta, x, d, weight, period, span, lag=0):
        r, a, e = x
        for key, t in [("A", a), ("AE", a + e)]:
            y = r + t
            if lag != "base":
                i, j = s.pairs(np.arange(len(d)), lag)
                result = s.moments(y[i], t[j], d[i], weight)
            else:
                result = s.moments(y, t, d, weight)
            rows.append(
                dict(**meta, period=period, span=span, lag=lag, term=key, **result)
            )
        if lag == "base":
            p = d / d.sum()
            a = a - p @ a
            e = e - p @ e
            r = r - p @ r
            for row in rows[-2:]:
                for k, u, b in [
                    ("varA", a, a),
                    ("varE", e, e),
                    ("AE", a, e),
                    ("RA", r, a),
                    ("RE", r, e),
                ]:
                    row[k] = (p @ (u * b)) @ (weight / weight.sum())
            check(
                rows[-1]["varT"],
                rows[-1]["varA"] + rows[-1]["varE"] + 2 * rows[-1]["AE"],
                rtol=1e-10,
                atol=1e-16,
            )

    def assess(meta, x, d, weight, periods):
        for period, i in periods:
            record(meta, [a[i] for a in x], d[i], weight, period, span, "base")
        if (
            span == 1
            and meta["region"] == "Global"
            and meta["weight"] == "area"
            and meta["kind"] in ["native", "box"]
        ):
            for lag in PLAN["lags"]:
                record(meta, x, d, weight, "phase", 1, lag)
            if len(d) == 179:
                for key, t in [("A", x[1]), ("AE", x[1] + x[2])]:
                    for f, a, b, c, q, p, h in s.spectrum(x[0] + t, t, weight):
                        spec.append(
                            dict(
                                **meta,
                                term=key,
                                cycles_year=f,
                                required=a,
                                evaluated=b,
                                co=c,
                                quad=q,
                                phase=p,
                                coherence=h,
                            )
                        )

    def process(case, x, d, span):
        periods = list(windows(span)) if case == "G" else [("all", np.arange(len(d)))]
        for shift in range(2):
            nested = wet & ok
            for n in [2, 4, 8]:
                ids, _, _ = s.boxes(labels[shift][n.bit_length() - 1], nested, n, w)
                nested = np.isin(np.arange(len(w)), ids)
            for n in [1, 2, 4, 8]:
                if n == 1 and shift:
                    continue
                if mode == "bench" and (shift or n != 2):
                    continue
                for kind in ["native"] if n == 1 else ["box", "nested", "volume"]:
                    if kind != "box" and n > 1 and (case != "G" or span > 1):
                        continue
                    weight = v if kind == "volume" else w
                    ids, op, total = s.boxes(
                        labels[shift][n.bit_length() - 1],
                        ok if n == 1 else nested if kind == "nested" else ok & wet,
                        n,
                        weight,
                    )
                    if not len(ids):
                        continue
                    vals = [(op @ b.T).T for b in x]
                    area = op @ (w / weight) * total
                    volume = op @ (v / weight) * total

                    def volume_mean(b):
                        return (op @ (b * v / weight)) * total / volume

                    chi = volume_mean(speed[5]) * days.mean() / n
                    classes = np.digitize(chi, [0.25, 0.5, 1])
                    classes[~np.isfinite(chi)] = -1
                    membership = {
                        k: (op @ u.astype(float)) > 1 - 1e-10 for k, u in groups.items()
                    }
                    if case == "G" and span == 1 and kind in ["box", "native"]:
                        speed_mean = volume_mean(speed[2])
                        net = np.hypot(volume_mean(speed[0]), volume_mean(speed[1]))
                        arspeed = op @ speed[3]
                        fluxspeed = volume_mean(speed[4]) / speed_mean
                        for j in range(len(area)):
                            inventory.append(
                                dict(
                                    scale=n,
                                    shift=shift,
                                    box=j,
                                    area=area[j],
                                    volume=volume[j],
                                    chi=chi[j],
                                    chiMin=chi[j] * days.min() / days.mean(),
                                    chiMax=chi[j] * days.max() / days.mean(),
                                    volumeSpeed=speed_mean[j],
                                    areaSpeed=arspeed[j],
                                    net=net[j],
                                    speedWeighted=fluxspeed[j],
                                    km=speed_mean[j] * days.mean() * 86.4,
                                    children=" ".join(
                                        map(
                                            str,
                                            op.indices[op.indptr[j] : op.indptr[j + 1]],
                                        )
                                    ),
                                )
                            )
                    for c in range(-1, 4):
                        membership[f"chi{c}"] = classes == c
                    for region, keep in membership.items():
                        if not keep.any() or (
                            region != "Global"
                            and (
                                case != "G"
                                or kind in ["nested", "volume"]
                                or span not in [1, 6]
                            )
                        ):
                            continue
                        if mode == "bench" and region != "Global":
                            continue
                        children = op[keep].indices
                        meta = dict(
                            case=case,
                            kind=kind,
                            scale=n,
                            shift=shift,
                            region=region,
                            weight="volume" if kind == "volume" else "area",
                            area=area[keep].sum(),
                            volume=volume[keep].sum(),
                            fraction=area[keep].sum() / w[ok].sum(),
                            excluded=w[ok].sum() - area[keep].sum(),
                        )
                        for k, u in groups.items():
                            meta["share_" + k] = (
                                w[children] @ u[children] / meta["area"]
                            )
                        pp = (
                            periods
                            if region == "Global" or region.startswith("chi")
                            else periods[:1] + periods[1:7:2]
                        )
                        assess(meta, [b[:, keep] for b in vals], d, total[keep], pp)
                        if n == 1 and region == "Global" and case == "G" and span > 1:
                            for period, windows_i in pp:
                                counts = np.bincount(
                                    (windows_i[:, None] + np.arange(span)).ravel(),
                                    minlength=len(days),
                                )
                                ix = counts > 0
                                record(
                                    dict(meta, kind="matched_time"),
                                    [b[ix][:, ok] for b in single],
                                    days[ix] * counts[ix],
                                    w[ok],
                                    period,
                                    span,
                                    "base",
                                )
                        if n > 1 and kind == "box" and span == 1 and case == "G":
                            assess(
                                dict(meta, kind="matched"),
                                [b[:, children] for b in x],
                                d,
                                w[children],
                                pp,
                            )
                        if n == 1 and case == "G" and not region.startswith("chi"):
                            assess(
                                dict(meta, kind="mean"),
                                [
                                    (b[:, keep] @ (total[keep] / total[keep].sum()))[
                                        :, None
                                    ]
                                    for b in vals
                                ],
                                d,
                                np.ones(1),
                                pp,
                            )

    if mode in ["bench", "observed"]:
        theta = xr.open_dataset(G / "mapped_observed_terms.nc").temperature.values
        terms = [
            "advection",
            "exchange",
            "raw_turbulent",
            "raw_ekman",
            "gamma",
            "diffusion",
        ]
        for span in [1, 3] if mode == "bench" else [1, 2, 3, 6]:
            rates = []
            for k in terms:
                b, d = s.integrate(z["term_" + k].values, days, span)
                rates.append(b)
            y = (theta[span:] - theta[:-span]) / d[:, None]
            r = y - sum(rates)
            check(r[:, ok], s.integrate(z.B.values, days, span)[0][:, ok], atol=1e-13)
            if span == 1:
                single = [r, *rates[:2]]
            process("G", [r, *rates[:2]], d, span)
            print(span, len(rows), time.perf_counter() - start)
            del rates
    else:
        for case in ["B0", "D0"]:
            f = np.load(D / (case + ".npz"))
            for k in ["native", "primary", "applied_native", "applied_primary"]:
                values = [f[k.split("_")[-1] + "_" + j] for j in "RAE"]
                if k.startswith("applied"):
                    for key in ["A", "E", "AE"]:
                        t = sum(values["RAE".index(j)] for j in key)
                        y = sum(f["actual_" + j] for j in key)
                        cross.append(
                            dict(
                                case=case,
                                operator=k,
                                term=key,
                                **s.moments(y, t, f["days"], w[ok]),
                            )
                        )
                    continue
                for span in [1, 2, 3, 6]:
                    fields = []
                    for q in values:
                        b, d = s.integrate(q, f["days"], span)
                        a = np.zeros((len(d), len(ok)))
                        a[:, ok] = b
                        fields.append(a)
                    process(case + "_" + k, fields, d, span)
    for k, records in [
        ("metrics", rows),
        ("boxes", inventory),
        ("spectra", spec),
        ("applied", cross),
    ]:
        if records:
            table(D / (mode + "_" + k + ".csv"), records)
    print("seconds", time.perf_counter() - start)


if __name__ == "__main__":
    main(sys.argv[1])
