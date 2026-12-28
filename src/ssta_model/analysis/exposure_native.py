"""Interior flow-relative native gradients on actual connected stencils."""

from pathlib import Path

import numpy as np

from . import connectivity_pair as p
from .historical_exposure import DAY
from .historical_work import check


def components(gx, gy, u, v):
    speed = np.hypot(u, v)
    if not np.all(speed > 0):
        raise ValueError("Undefined flow orientation")
    along = (gx * u + gy * v) / speed
    across = (gy * u - gx * v) / speed
    np.testing.assert_allclose(
        along**2 + across**2, gx**2 + gy**2, atol=1e-14, rtol=1e-10
    )
    return along, across


def diagnostics(h, folder):
    with np.load(folder / (h + "_geometry.npz")) as z:
        masks = {k[5:]: z[k] for k in z.files if k.startswith("mask_")}
    with np.load(p.A / (h + ".npz")) as file:
        meta = dict(file)
    core = masks["core"]

    def directional(k):
        return meta[k].reshape(4, -1)

    neighbours = directional("neighbour")
    length = directional("supported_length_m")
    use = (
        core & (length > 0).all(0) & (neighbours >= 0).all(0) & core[neighbours].all(0)
    )
    idx = np.flatnonzero(use)
    depth = meta["depth"].ravel()
    f = directional("outward")[:, idx] / (length[:, idx] * depth[idx])
    u, v = (f[1] - f[0]) / 2, (f[3] - f[2]) / 2
    ok = np.hypot(u, v) > 0
    idx, u, v = idx[ok], u[ok], v[ok]
    west, east, north, south = neighbours[:, idx]
    lat = meta["latitude"].ravel()
    dx = 6371 * np.deg2rad(1.0) * np.cos(np.deg2rad(lat[idx]))
    dy = 6371 * np.deg2rad(lat[north] - lat[south])
    assert np.all((dx > 0) & (dy > 0))
    area = meta["area"].ravel()
    provider = p.b.provider(Path("."), h)
    rows = []
    for i, m in enumerate(p.MONTHS, 1):
        a, b = provider(i)
        field = p.field(p.B / "B0" / h / m / "states.nc").ravel()
        source = (
            (a + np.where(np.isfinite(b), b, 0)).ravel() * DAY / (1025 * 3990 * depth)
        )
        for key, x in [("B0", field), ("Sum", source)]:
            gx = (x[east] - x[west]) * 100 / dx
            gy = (x[north] - x[south]) * 100 / dy
            along, across = components(gx, gy, u, v)
            for name, mask in masks.items():
                j = mask[idx]
                if not j.any():
                    continue
                wt = area[idx[j]]
                values = {
                    k: np.average(t[j] ** 2, weights=wt)
                    for k, t in dict(
                        east=gx, south=gy, along=along, across=across
                    ).items()
                }
                check(
                    values["east"]
                    + values["south"]
                    - values["along"]
                    - values["across"],
                    sum(values.values()),
                )
                rows.append(
                    dict(
                        h=h,
                        region=name,
                        month=m,
                        field=key,
                        n=j.sum(),
                        area=wt.sum(),
                        **values,
                    )
                )
    return rows
