"""Spatial constraints, thermal spectrum and isolated real-grid transport."""

import numpy as np
from e04g5a import CACHE, HEMS, HOURS, PHASES, D, admit, rep, save
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import eigsh


def quantiles(x, w):
    i = np.argsort(x)
    return x[
        i[
            np.searchsorted(
                np.cumsum(w[i]), np.array([0.001, 0.01, 0.1, 0.5, 0.9, 0.99]) * w.sum()
            )
        ]
    ].tolist()


def geography(r):
    g = r.grid
    d = r.data
    y, x = np.unravel_index(g.active, g.shape)
    lat, lon = d["latitude"][y], d["longitude"][x]
    a = d["area"][y, x]
    v = g.volume
    rate = g.absolute_rate
    hours = np.divide(0.25 / 3600, rate, out=np.full_like(rate, np.inf), where=rate > 0)
    internal = ~g.open
    graph = coo_matrix(
        (np.ones(internal.sum()), (g.left[internal], g.right[internal])),
        shape=(len(v), len(v)),
    ).tocsr()
    hops = dijkstra(
        graph,
        directed=False,
        indices=np.unique(g.open_cell),
        min_only=True,
        unweighted=True,
    )
    masks = rep.masks_for(r)
    wet = d["active"]
    coast = wet & (~np.roll(wet, 1, 1) | ~np.roll(wet, -1, 1))
    coast[1:] |= wet[1:] & ~wet[:-1]
    coast[:-1] |= wet[:-1] & ~wet[1:]
    ob = r.s.additional_rate
    masks.update(
        wet_edge=coast,
        high_latitude=wet & (abs(d["latitude"][:, None]) >= 65),
        rapid=wet & (ob >= np.quantile(ob[wet], 0.99)),
        shallow=wet & (d["H"] < 50),
    )
    np.savez_compressed(
        D / (r.h + ".npz"),
        lat=lat,
        lon=lon,
        hours=hours,
        area=a,
        volume=v,
        absolute=rate,
        inward=g.inward_rate,
        outward=rate - g.inward_rate,
        hops=hops,
        obduction=ob,
        **masks,
    )
    order = np.argsort(hours)
    cells = []
    for j in order[:10]:
        faces = {}
        for i in np.flatnonzero((g.left == j) | (g.right == j)):
            left = g.left[i] == j
            side = ("ES" if left else "WN")[int(g.axis[i])]
            faces[side] = [float(g.flux[i] if left else -g.flux[i]), bool(g.open[i])]
        cells.append(
            dict(
                lat=float(lat[j]),
                lon=float(lon[j]),
                H=float(v[j] / a[j]),
                area=float(a[j]),
                hours=float(hours[j]),
                inward=float(g.inward_rate[j]),
                absolute=float(rate[j]),
                hops=int(hops[j]) if np.isfinite(hops[j]) else None,
                faces=faces,
                regions=[k for k, m in masks.items() if m[y[j], x[j]]],
            )
        )
    return dict(
        n=len(v),
        unlimited=int(np.isinf(hours).sum()),
        cells=cells,
        max_inward=float(g.inward_rate.max()),
        exclude={
            str(i): float(hours[order[i]])
            for i in (
                0,
                1,
                10,
                int(np.ceil(0.001 * len(v))),
                int(np.ceil(0.01 * len(v))),
            )
        },
        distribution={
            k: dict(
                hours=quantiles(hours, w),
                fraction=(
                    np.histogram(hours, [0, 2, 4, 6, 12, 24, 48, np.inf], weights=w)[0]
                    / w.sum()
                ).tolist(),
            )
            for k, w in zip(
                ["cells", "area", "volume"], [np.ones_like(v), a, v], strict=True
            )
        },
    )


def amplification(z):
    return (1 - z / 2) / (1 + z / 2)


def thermal(r):
    s = r.s
    g = s.geometry
    surface = g.area * s.gamma / s.rho_cp / g.mass
    ob = (
        s.additional_mass_rate / g.mass
        if s.additional_rate is not None
        else np.zeros_like(surface)
    )
    mix = g.matrix.diagonal() / g.mass
    scale = diags(g.mass**-0.5)
    op = scale @ g.matrix @ scale + diags(surface + ob)
    val, vec = eigsh(
        op,
        k=1,
        which="LA",
        v0=np.random.default_rng(42).standard_normal(len(surface)),
        tol=1e-10,
    )
    rate = float(val[0])
    dof = int(np.argmax(abs(vec[:, 0])))
    native = g.active[np.flatnonzero(g.mapping == dof)[0]]
    y, x = np.unravel_index(native, g.shape)

    def stats(x):
        m = x > 0
        return dict(
            fast_days=float(1 / x.max() / 86400),
            volume_days=quantiles(1 / x[m] / 86400, g.mass[m]),
            zero=int((~m).sum()),
        )

    return dict(
        surface=stats(surface),
        diffusion=stats(mix),
        obduction=stats(ob) if ob.any() else None,
        diagonal=stats(surface + ob + mix),
        fast=rate,
        strongest_component=[
            float(r.data["latitude"][y]),
            float(r.data["longitude"][x]),
        ],
        residual=float(np.linalg.norm(op @ vec[:, 0] - rate * vec[:, 0]) / rate),
        upper=float((surface + ob + 2 * mix).max()),
        slow_bounds=[
            float((surface + ob).min()),
            float(np.average(surface + ob, weights=g.mass)),
        ],
        modes={
            str(h): [float(np.exp(-rate * h * 3600)), amplification(rate * h * 3600)]
            for h in HOURS
        },
    )


def transport(g, t, boundary, n, seconds):
    state = t.copy()
    dt = seconds / n
    lo, hi = t.min(), t.max()
    external = correction = 0.0
    for j in range(n):
        old = state
        for k in (j, j + 1):
            values = boundary(k * dt)
            for x in g.incoming(values):
                if x.size:
                    lo, hi = min(lo, x.min()), max(hi, x.max())
            rhs, b = g.rhs_numpy(state, values)
            state = state + dt * rhs
            if not (state.min() >= lo - 2e-11 and state.max() <= hi + 2e-11):
                raise ValueError("Euler envelope")
            external += dt / 2 * b["external_outward_K_m3_s"]
            correction += dt / 2 * b["divergence_correction_K_m3_s"]
        state = 0.5 * old + 0.5 * state
    change = g.volume * (state - t)
    error = abs(change.sum() + external - correction) / max(
        abs(change).sum(), abs(external), abs(correction), 1.0
    )
    if not error <= 1e-10:
        raise ValueError("Content closure")
    return state, float(error)


def screen(r):
    g = r.item["grid"]
    y, x = np.unravel_index(g.active, g.shape)
    wave = np.cos(2 * np.pi * x / g.shape[1]) * np.sin(np.pi * y / g.shape[0])
    pulse = np.zeros_like(wave)
    pulse[np.argsort(g.absolute_rate)[-2:]] = [1.0, -1.0]
    duration = 86400
    result = {}
    for name, t in dict(
        smooth=wave, front=np.sign(wave), pulse=pulse, constant=np.ones_like(wave)
    ).items():

        def boundary(seconds, constant=name == "constant"):
            return (
                np.full_like(
                    g.outward, 1.0 if constant else 2 * seconds / duration - 1
                ),
            )

        seen = {}
        for target in [0.125, 0.2, 0.25, 0.30, 0.375, 0.5]:
            n = int(np.ceil(duration / (target / g.absolute_rate.max())))
            if n in seen:
                seen[n]["targets"].append(target)
                continue
            state, error = transport(g, t, boundary, n, duration)
            if target == 0.125:
                fine = state
            if target == 0.25:
                original, log = g.advance(t, duration, boundary, "muscl", cfl=0.25)
                assert log["substeps"] == n
                np.testing.assert_allclose(state, original, atol=2e-13, rtol=0)
            if name == "constant":
                np.testing.assert_array_equal(t, state)
            cfl = float(g.absolute_rate.max() * duration / n)
            seen[n] = dict(
                targets=[target],
                actual=cfl,
                exceeds=cfl > 0.25,
                closure=error,
                minimum=float(state.min()),
                maximum=float(state.max()),
                rms=float(np.average((state - fine) ** 2, weights=g.volume) ** 0.5),
                peak=float(abs(state - fine).max()),
            )
        result[name] = seen
    return result


if __name__ == "__main__":
    a, rs, _ = admit(CACHE)
    result = {}
    for h in HEMS:
        r = rs["L0", h]
        result[h] = dict(
            geography=geography(r),
            thermal={p: thermal(rs[p, h]) for p in PHASES},
            cfl=screen(r),
        )
        print(h, flush=True)
    a.verify()
    save(D / "limits.json", result)
