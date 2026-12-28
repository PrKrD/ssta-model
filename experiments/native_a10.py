"""Stream the original signed ADV and volume faces, not a second reconstruction."""

import sys

import numpy as np
import xarray as xr
from a10 import D, checksum, read, save
from baseline_a10 import ec, er, es, inputs

from ssta_model.analysis import ecco_pairing as ep


def transports(n, count):
    t, j, i = [n[k].values for k in ("tile", "j", "i")]
    links = er.neighbours(t, j, i)
    seam = (t == 10) & (j == 89)
    assert seam.sum() == 13 and (links[3, seam] >= 0).all()
    area = n.area.values
    f = n.fraction.values

    def column(v):
        return np.stack([er.weighted_column(v, w) for w in f])

    def signed(ds, g, volume):
        keys = (
            ["UVELMASS", "VVELMASS", "WVELMASS"]
            if volume
            else ["ADVx_TH", "ADVy_TH", "ADVr_TH"]
        )
        sides = []
        for k, mask, metric in zip(keys[:2], ["hFacW", "hFacS"], ["dyG", "dxG"]):
            s = np.where(g[mask].values > 0, ds[k].values[0], 0).astype(float)
            if volume:
                s *= g.drF.values.astype(float)[:, None, None, None] * g[metric].values
            sides.append(s)
        a = er.region_faces(*sides, t, j, i)
        np.testing.assert_array_equal(a[3][:, seam], a[0][:, links[3, seam]])
        v = ds[keys[2]].values[0, ..., t, j, i].T.astype(float)
        return a, v if volume else v / area

    def partition(a):
        shared = np.zeros((3, len(t)))
        external = np.zeros_like(shared)
        step = np.zeros_like(shared)
        for side, nb in enumerate(links):
            v = (-1) ** side * a[side] / area
            external += column(v) * (nb < 0)
            step += (np.maximum(f - f[:, :, nb], 0) * v).sum(1) * (nb >= 0)
            shared += (np.minimum(f, f[:, :, nb]) * v).sum(1) * (nb >= 0)
        es.gate((shared * area).sum(1), 0, (abs(shared) * area).sum(1))
        return external, step, shared

    def vertical(v):
        return column(np.vstack([v[1:], np.zeros_like(v[:1])]) - v)

    def lateral(a):
        return column((a[0] - a[1] + a[2] - a[3]) / area)

    result = []
    with xr.open_dataset(er.RAW / "GRID_GEOMETRY_ECCO_V4r4_native_llc0090.nc") as g:
        geo = er.geometry(g)
        for key in geo.data_vars:
            np.testing.assert_array_equal(geo[key], n[key])
        for r, date in enumerate(er.DATES[:count]):

            def file(tag):
                return (
                    er.RAW
                    / f"OCEAN_3D_{tag}_FLUX_mon_mean_{str(date)[:7]}_ECCO_V4r4_native_llc0090.nc"
                )

            with (
                xr.open_dataset(file("TEMPERATURE")) as ds,
                xr.open_dataset(file("VOLUME")) as dv,
            ):
                a, z = signed(ds, g, False)
                u, v = signed(dv, g, True)
            for key, side, unit in [("adv", a, er.RHO_CP), ("volume", u, 1)]:
                ex, step, shared = partition(side)
                for suffix, y in [("_external", ex), ("_step", step)]:
                    es.gate(y * unit, n[key + suffix].values[r], abs(y * unit))
                es.gate(
                    ex + step + shared, lateral(side), abs(ex) + abs(step) + abs(shared)
                )
            np.testing.assert_array_equal(-v[0], n.volume_top.values[r])
            np.testing.assert_array_equal(-z[0] * er.RHO_CP, n.adv_top.values[r])
            for val, k in [
                (lateral(u), "lateral_volume"),
                (vertical(v), "vertical_volume"),
                (lateral(a) * er.RHO_CP, "horizontal_advection"),
                (vertical(z) * er.RHO_CP, "vertical_advection"),
            ]:
                np.testing.assert_array_equal(val, n[k].values[r])
            # Top mass heat resides in the surface group, not a second ADV flux.
            low = v.copy()
            low[0] = 0
            es.gate(vertical(low), vertical(v) + v[0], 1)
            partition(a - 10 * u)
            result.append(
                np.stack([lateral(a - 10 * u), vertical(z - 10 * low)], -1) * er.RHO_CP
            )
            if r % 10 == 0:
                print(date)
    return np.array(result)


def run(bench):
    assert (
        checksum(D / "declaration.json")
        == "328c734fd384a6e502107b05e1cc6e20c4a22fe2338969d8649829ee59182e8e"
    )
    assert read(D / "baseline.json")["complete"] == 90
    n, m = inputs()
    count = 2 if bench else 60
    shifted = transports(n, count)
    errors = []
    for i, cut in enumerate(er.CUTS):
        d = n.isel(cut=i, month=slice(count), boundary=slice(count + 1))
        old = ep.native(d, 0, np.stack([d[k].values for k in er.HEAT[:2]], -1))
        new = ep.native(d, 10, shifted[:, i])

        def check(name, x, y, scale=1):
            delta = abs(x - y)
            ratio = delta / np.maximum(1, scale)
            r, p = np.unravel_index(ratio.argmax(), ratio.shape)
            errors.append(
                dict(
                    cut=cut,
                    term=name,
                    maximum=delta.max(),
                    rms=np.sqrt(np.mean(delta**2)),
                    scaled=ratio.max(),
                    month=str(er.DATES[r])[:7],
                    cell=int(p),
                    tile=int(n.tile[p]),
                    j=int(n.j[p]),
                    i=int(n.i[p]),
                )
            )
            es.gate(x, y, scale)

        for k, name in enumerate(er.HEAT):
            q = old["heat"][..., k] - 10 * er.RHO_CP * old["volume"][..., k]
            check(
                "flux_" + name,
                new["heat"][..., k],
                q,
                abs(old["heat"]).sum(-1) + 10 * er.RHO_CP * abs(old["volume"]).sum(-1),
            )
            check(
                "paired_" + name,
                new["paired"][..., k],
                old["paired"][..., k],
                abs(old["paired"][..., k]),
            )
            check(
                "raw_" + name,
                new["raw"][..., k] - old["raw"][..., k],
                -10
                * old["volume"][..., k]
                * d.seconds.values[:, None]
                / ep.midpoint(d.h.values),
            )
        check(
            "move",
            new["raw"][..., 8] - old["raw"][..., 8],
            10 * np.diff(d.h.values, axis=0) / ep.midpoint(d.h.values),
        )
        check("total", new["paired"].sum(-1), np.diff(d.T.values, axis=0))
        check("historical", new["raw"].sum(-1), np.diff(d.T.values, axis=0))
        if bench:
            continue
        es.gate(old["raw"], es.raw(d)["T"], 1)
        for eq in [False, True]:
            for key in ["raw", "paired"]:
                x, j = ep.fit(old["state"], old[key], ec.DT, ec.ALL, eq)
                y, later = ep.fit(new["state"], new[key], ec.DT, ec.ALL, eq)
                es.gate(x, y, 1)
                check(f"{eq}_{key}_calendar", j[..., -1], later[..., -1])
                if key == "paired":
                    for k, name in enumerate(er.HEAT):
                        check(f"{eq}_anomaly_" + name, j[..., k], later[..., k])
        with (D / (cut + ".npz")).open("xb") as file:
            np.savez_compressed(
                file,
                **{
                    f"{k}{c}": a for c, z in [(0, old), (10, new)] for k, a in z.items()
                },
            )
    print(max(errors, key=lambda e: e["scaled"]))
    if not bench:
        save(
            D / "errors.json", es.serial({str(i): row for i, row in enumerate(errors)})
        )


if __name__ == "__main__":
    run(sys.argv[1] == "bench")
