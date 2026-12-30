"""Signed stage traces, mass projections and neighbouring stiff-band proxies."""

import sys

import numpy as np
import xarray as xr
from e04g5b import CACHE, HEMS, PHASES, D, admit, read, save
from e04g5b_compare import folder, grid, months
from scipy.sparse import diags
from scipy.sparse.linalg import splu


def checker(r):
    s = r.s
    g = s.geometry
    shape = g.shape
    h = r.h
    mode = np.load(D / f"{h}-False.npz")["mode"]
    i, j = np.unravel_index(np.nanargmax(abs(mode)), shape)
    y, x = np.indices(shape)
    box = (abs(y - i) <= 1) & (np.minimum(abs(x - j), shape[1] - abs(x - j)) <= 4)
    t = np.where(box, (-1.0) ** (x + y), 0.0)
    loss = g.area * s.gamma / s.rho_cp + s.additional_mass_rate
    K = g.matrix + diags(loss)
    v = g.reduce(t, s.native_mass) / g.mass
    results = {}
    for hours in [1, 6, 12, 24]:
        dt = hours * 3600
        op = splu((diags(g.mass) + K * (dt / 2)).tocsc())
        old = v.copy()
        rows = []
        for _ in range(24 // hours):
            old = op.solve(g.mass * old - dt / 2 * (K @ old))
            values = g.expand(old)
            rows.append(
                [
                    float(np.sum(g.mass * v * old) / np.sum(g.mass * v * v)),
                    float(np.sum(g.mass * old**2) / np.sum(g.mass * v * v)),
                    float(np.nanmax(abs(values[~box]))),
                    float(
                        np.nansum(values[box] * (r.data["area"] * r.data["H"])[box])
                        * s.rho_cp
                    ),
                ]
            )
        results[hours] = rows
    return results


def band(g, lat, offset):
    wet = g["active"]
    distance = abs(g["latitude"][:, None] - lat)
    return np.where(
        (distance >= offset)
        & (distance < offset + 2)
        & wet
        & np.roll(wet, 1, 1)
        & np.roll(wet, -1, 1)
    )


def diagnose(tag, h):
    g, _ = grid(h)
    vol = g["area"] * g["H"]
    z = np.load(D / f"{h}-False.npz")
    w = z["weights"]
    mode = z["mode"]
    peak = np.unravel_index(np.nanargmax(abs(mode)), mode.shape)
    lat = g["latitude"][peak[0]]
    series = []
    out = []
    for m in months(tag):
        f = folder(tag, h, m)
        for p in PHASES:
            if p == "L_control" and tag.startswith("f"):
                continue
            log = read(folder(tag, h, m, p) / "monitor.json")
            a = np.array(
                [row["high_mode_projection_K"] for row in log if row["operator"] == "B"]
            )
            series.append(
                dict(
                    m=m,
                    p=p,
                    projection=a.tolist(),
                    peak=float(abs(a).max()),
                    alternating=int(np.sum(a[1:] * a[:-1] < 0)),
                    gradient=max(row["gradient_rms_K_100km"] for row in log),
                    jump=max(row["neighbour_contrast_maximum_K"] for row in log),
                )
            )
        with xr.open_dataset(f / "states.nc") as ds:
            v = ds.temperature_anomaly.values
            projection = np.nan_to_num(v.reshape(len(v), -1)) @ w.T
            rows = []
            for offset in (0, 2):
                y, x = band(g, lat, offset)
                if not len(x):
                    continue
                q = v[:, y, x]
                noise = q - 0.5 * (v[:, y, x - 1] + v[:, y, (x + 1) % v.shape[2]])

                def rms(t, y=y, x=x):
                    return np.sqrt(np.average(t**2, axis=1, weights=vol[y, x]))

                diff = np.diff(noise, axis=0)
                alternating = 0.5 * (diff[1:] - diff[:-1])
                rows.append(
                    dict(
                        offset=offset,
                        n=len(x),
                        peak=float(abs(noise).max()),
                        rms=float(rms(noise).max()),
                        temperature=float(rms(q).max()),
                        alternation=float(rms(alternating).max())
                        if len(alternating)
                        else None,
                        heat_J=float(np.max(abs(noise @ vol[y, x])) * 1025 * 3990),
                        variance_ratio=float(
                            np.sum(noise**2 * vol[y, x]) / np.sum(q**2 * vol[y, x])
                        ),
                    )
                )
            out.append(
                dict(
                    m=m,
                    projection=projection.tolist(),
                    bands=rows,
                    modal_peak=float(abs(projection).max()),
                    fastest_peak=float(abs(projection[:, -1]).max()),
                    modal_heat_J=float(
                        abs(np.nansum(mode * vol))
                        * 1025
                        * 3990
                        * abs(projection[:, -1]).max()
                    ),
                )
            )
    return dict(stage=series, completed=out)


def compact(tag):
    out = {}
    for h, v in read(D / tag / "modes.json").items():
        a = [x for x in v["stage"] if x["p"] == "L0"]
        b = v["completed"]
        rows = [x["bands"][0] for x in b]
        out[h] = dict(
            proxy=max(x["peak"] for x in a),
            flips=sum(x["alternating"] for x in a),
            pairs=sum(len(x["projection"]) - 1 for x in a),
            gradient=max(x["gradient"] for x in a),
            jump=max(x["jump"] for x in a),
            three=max(x["modal_peak"] for x in b),
            fastest=max(x["fastest_peak"] for x in b),
            heat_J=max(x["modal_heat_J"] for x in b),
            band=max(x["rms"] for x in rows),
            alternation=max(
                x["alternation"] for x in rows if x["alternation"] is not None
            ),
            neighbour=max(
                (x["bands"][1]["rms"] for x in b if len(x["bands"]) > 1), default=None
            ),
        )
    return out


if __name__ == "__main__":
    if not (D / "checker.json").exists():
        a, rs, _ = admit(CACHE)
        result = {h: checker(rs["L0", h]) for h in HEMS}
        a.verify()
        save(D / "checker.json", result)
    for tag in sys.argv[1:]:
        if not (D / tag / "modes.json").exists():
            save(D / tag / "modes.json", {h: diagnose(tag, h) for h in HEMS})
        print(tag, compact(tag), flush=True)
