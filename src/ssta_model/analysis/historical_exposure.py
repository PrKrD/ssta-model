"""Fixed B0 endpoint contributions, assigned to original cells and oriented faces."""

from pathlib import Path

import numpy as np

from ssta_model.core.preview import MonthlyInflow

from . import connectivity_pair as p
from . import historical_work as w
from .long_reference import fronts

DAY = 86400


def distribution(x, weight):
    use = np.isfinite(x) & (weight > 0)
    if not use.any():
        return None
    x = x[use]
    weight = weight[use]
    order = x.argsort()
    return np.interp(
        [0.05, 0.5, 0.95], np.cumsum(weight[order]) / weight.sum(), x[order]
    ).tolist()


def classify(a, b, eligible, mc):
    centered = (a + b) / 2
    constant = (np.maximum(abs(a), abs(b)) <= 1e-12) & eligible
    extremum = (a * b < 0) & eligible & ~constant
    limited = eligible & ~constant & (abs(mc - centered) > 1e-12)
    return dict(
        limited=limited,
        extremum=extremum,
        constant=constant,
        centered=eligible & ~constant & ~limited,
        flat_edge=eligible & ~constant & (a * b == 0),
        fallback=~eligible,
    )


def static(h, item, g, s, out):
    d = item["data"]
    with np.load(p.A / (h + ".npz")) as file:
        meta = dict(file)
    active = d["active"]
    core = d["core"]
    np.testing.assert_array_equal(meta["all"], active)
    area = d["area"]
    volume = area * d["H"]
    _, _, _, groups, weights, op = p.cases.context(Path("."), "observations")[0]
    offset = 0 if h == "north" else active.size
    part = slice(offset, offset + active.size)
    interior = (
        weights[groups["fully_supported_interior"], part]
        .sum(0)
        .A1.reshape(active.shape)
        > 0
    )
    masks = {
        k: meta[k]
        for k in [
            "all",
            "O02",
            "Q120",
            "Q90",
            "lt50",
            "mid",
            "ge150",
            "rapid",
            "North Atlantic",
            "North Pacific",
            "South Atlantic",
            "South Pacific",
            "Southern Indian Ocean",
        ]
    }
    masks.update(
        core=core,
        fringe=active & ~core,
        coast=meta["coast_km"] <= 100,
        interior=interior,
        **fronts(meta["latitude"], (meta["longitude"] + 180) % 360 - 180),
    )
    masks = {
        k: (mask & active).ravel() for k, mask in masks.items() if (mask & active).any()
    }
    use = ~g.open
    donor = g.active[g.donor[use]]
    ax = g.axis[use]
    orientation = 2 * ax + 1
    length = meta["supported_length_m"].reshape(4, -1)[orientation, g.native_left[use]]
    assert np.all(length > 0)
    F = abs(g.flux[use])
    speed = F / (length * d["H"].ravel()[donor])
    dx = 6371000 * np.deg2rad(0.5) * np.cos(np.deg2rad(meta["latitude"]))
    dy = 6371000 * np.deg2rad(0.5) * np.ones_like(dx)
    distance = np.where(ax, dy.ravel()[donor], dx.ravel()[donor])
    assert np.all(distance > 1)
    new = item["grid"]

    def eligible(grid):
        return np.stack([grid.slope_x, grid.slope_y])[ax, g.donor[use]]

    old = eligible(g)
    lost = old & ~eligible(new)
    assert lost.sum() == (3 if h == "north" else 0)
    g0 = s.geometry
    deg = np.bincount(g0.left, g0.conductance, minlength=len(g0.mass)) + np.bincount(
        g0.right, g0.conductance, minlength=len(g0.mass)
    )
    n = int(np.ceil(21600 / (0.25 / g.absolute_rate.max())))
    stats = dict(
        dx_m=dx,
        dy_m=dy,
        H=d["H"],
        area=area,
        volume=volume,
        active_fraction=d["active_fraction"],
        damping_days=s.rho_cp * d["H"] / s.gamma / DAY,
        diff_s=g0.expand(deg / g0.mass),
        G=g0.expand(deg),
        D=item["exchange"]["divergence_m3_s"],
        up_s=item["exchange"]["lambda"],
    )
    for k, value in dict(
        cfl=g.absolute_rate * 21600 / n,
        absolute_s=g.absolute_rate,
        turnover_days=2 / np.maximum(g.absolute_rate, 1e-300) / DAY,
    ).items():
        stats[k] = np.full(active.shape, np.nan)
        stats[k][core] = value
    face = dict(
        speed=speed,
        abs_flux=F,
        length=length,
        partial=meta["wet"].reshape(4, -1)[orientation, g.native_left[use]]
        / meta["potential"].reshape(4, -1)[orientation, g.native_left[use]],
        spacing=distance,
        **{f"km{t}": speed * DAY * t / 1000 for t in (1, 7, 30)},
    )
    for k, v in stats.items():
        stats[k] = v.ravel()
    owner = area.ravel()[donor]
    face_masks = {k: x[donor] for k, x in masks.items()}
    face_masks.update(
        weak=speed < 0.05,
        moderate=(speed >= 0.05) & (speed < 0.1),
        strong=speed >= 0.1,
        zonal=ax == 0,
        meridional=ax == 1,
        **{
            k: (ax == i) & (g.flux[use] * sign > 0)
            for i, sign, k in [
                (0, 1, "east"),
                (0, -1, "west"),
                (1, 1, "south"),
                (1, -1, "north"),
            ]
        },
    )
    for k in ["Q120", "ge150", "Gulf_Stream", "Kuroshio", "interior"]:
        if k in face_masks:
            face_masks[k + "_fast"] = face_masks[k] & (speed >= 0.05)
    inventory = {}
    for k, mask in face_masks.items():
        a = masks.get(k)
        rec = dict(
            count=mask.sum(),
            eligible=old[mask].sum(),
            lost=lost[mask].sum(),
            flux=F[mask].sum(),
            donor_area=owner[mask].sum(),
            face={
                name: [distribution(v[mask], z[mask]) for z in [owner, F]]
                for name, v in face.items()
            },
        )
        if a is not None:
            rec.update(
                cells=a.sum(),
                area=stats["area"][a].sum(),
                volume=stats["volume"][a].sum(),
                cell={
                    name: distribution(v[a], stats["area"][a])
                    for name, v in stats.items()
                },
            )
        inventory[k] = rec
    known = zero = 0
    for axis, k in [(1, "east"), (0, "south")]:
        relevant = core | np.roll(core, -1, axis)
        if axis == 0:
            relevant[-1] = False
        known += relevant.sum()
        zero += np.sum(relevant & (d[k] == 0))
    assert known - zero == len(g.flux)
    p.save(
        out / f"{h}_inventory.json",
        dict(groups=inventory, open=g.open.sum(), zero=zero, known=known, substeps=n),
    )
    np.savez_compressed(
        out / f"{h}_geometry.npz",
        **stats,
        **face,
        donor=donor,
        axis=ax,
        flux=g.flux[use],
        eligible=old,
        lost=lost,
        lat=meta["latitude"],
        lon=meta["longitude"],
        **{"mask_" + k: v for k, v in masks.items()},
    )
    return masks, face_masks, op[:, part], old, lost, distance


def traces(g, t, boundary, eligible):
    use = ~g.open
    q = g.reconstructed_faces(t, boundary)
    rate = g.rhs(t, boundary)[0]
    np.testing.assert_array_equal(q, g._q)
    err = abs(rate - g.rhs_numpy(t, boundary)[0]).max()
    assert err < 1e-12
    work, opened, div = w.transport(g, t, q, rate)
    f = g.flux[use]
    donor = g.donor[use]
    axis = g.axis[use]
    n = np.stack(g.slope_neighbours)
    a = t[donor] - t[n[2 * axis, donor]]
    b = t[n[2 * axis + 1, donor]] - t[donor]
    mc = g.monotonized_central(a, b)
    flags = classify(a, b, eligible, mc)
    center = np.where(eligible, (a + b) / 2, 0.0)
    unlimited = t[donor] + g.slope_sign[use] * center
    jump = t[g.right[use]] - t[g.left[use]]
    diff = q[use] - unlimited
    donor_work = -abs(f) * jump**2 / 2
    np.testing.assert_allclose(
        work - donor_work, f * (q[use] - t[donor]) * jump, atol=1e-10, rtol=1e-10
    )
    return (
        work,
        opened,
        div,
        flags,
        dict(
            donor=donor_work,
            unlimited=work - f * diff * jump,
            trace=abs(diff),
            jump=jump,
            curvature=np.where(eligible, abs(b - a), 0),
        ),
        err,
    )


def fixed(h, item, g, provider, out):
    s = w.solver(item)
    masks, face_masks, op, eligible, lost, distance = static(h, item, g, s, out)
    use = ~g.open
    F = abs(g.flux[use])
    geo = s.geometry
    active = item["data"]["active"]
    area = item["data"]["area"]
    heat = s.rho_cp * item["data"]["H"]
    grid = item["grid"]
    source = []
    frequency = np.zeros(len(F), int)
    accumulated = np.zeros(len(F))
    magnitude = np.zeros(len(F))
    records = []
    initial = p.field(p.B / f"initial_{h}.nc")
    assert not initial[active].any()
    for i, month in enumerate(p.MONTHS, 1):
        field = p.field(p.B / "B0" / h / month / "states.nc")
        control = p.field(p.B / "control" / h / month / "states.nc")
        b = (MonthlyInflow(g, control, control).after,)
        atm, ek = provider(i)
        source.append(
            [
                op @ np.where(active & np.isfinite(v), DAY * v / heat, 0.0).ravel()
                for v in [atm, ek]
            ]
        )
        t = field.ravel()[g.active]
        work, opened, div, flags, alt, err = traces(g, t, b, eligible)
        frequency += flags["limited"]
        accumulated += work
        magnitude += abs(work)
        terms, diff, x, _ = w.implicit(s, field, field, atm, ek, 0)
        np.testing.assert_allclose(
            geo.expand(x)[active], field[active], rtol=0, atol=1e-12
        )
        # Allocate negative edge work equally to incident DOFs, then by native volume.
        ends = (
            np.bincount(geo.left, diff, minlength=len(x))
            + np.bincount(geo.right, diff, minlength=len(x))
        ) / 2
        terms["diffusion"] = ends
        cell = {k: geo.expand(v / geo.mass).ravel() for k, v in terms.items()}
        volume = (area * item["data"]["H"]).ravel()
        cell = {k: v * volume for k, v in cell.items()}
        cell["E"] = 0.5 * volume * field.ravel() ** 2
        for k, v in dict(
            div=div,
            basal=-abs(div) / 2,
            up_A=-np.maximum(div, 0),
            down=-np.maximum(-div, 0) / 2,
        ).items():
            cell[k] = np.zeros(active.size)
            cell[k][g.active] = v
        w.check((cell["up_A"][g.active] - cell["up"][g.active]).sum(), abs(div).sum())
        stats = {}
        for k, mask in face_masks.items():
            f = F[mask]
            changed = flags["limited"][mask]
            grad = alt["jump"][mask] / distance[mask] * 1e5
            z = dict(
                mc=w.parts(work[mask]),
                donor=w.parts(alt["donor"][mask]),
                unlimited=w.parts(alt["unlimited"][mask]),
                flux_limited=f[changed].sum(),
                flux_trace=f @ alt["trace"][mask],
                gradient2=f @ (grad**2),
                gradient2_limited=f[changed] @ (grad[changed] ** 2),
                curvature=f @ alt["curvature"][mask],
                curvature_limited=f[changed] @ alt["curvature"][mask][changed],
                jump2=f @ (alt["jump"][mask] ** 2),
                **{name: v[mask].sum() for name, v in flags.items()},
            )
            if k in masks:
                cells = masks[k]
                z.update({name: w.parts(v[cells]) for name, v in cell.items()})
                opening = cells[g.active[g.open_cell]]
                z.update({name: w.parts(v[opening]) for name, v in opened.items()})
            stats[k] = z
        altq = grid.reconstructed_faces(t, b)
        assert not np.any((altq != g._q)[use] & ~lost)
        direct = (g.flux[use] * (altq[use] - g._q[use]) * alt["jump"]).sum()
        corrected = None
        if h == "north":
            with np.load(p.OUT / "pair/corrected" / (month + ".npz")) as z:
                y = field.copy()
                y[active] = z["endpoint"]
            v = y.ravel()[grid.active]
            q = grid.reconstructed_faces(v, b)
            corrected = w.transport(grid, v, q, grid.rhs(v, b)[0])[0].sum()
        records.append(
            dict(
                month=month,
                groups=stats,
                backend=err,
                direct=direct,
                corrected=corrected,
            )
        )
        if i % 12 == 0:
            print(h, month, flush=True)
    p.save(out / f"{h}_monthly.json", records)
    np.savez_compressed(
        out / f"{h}_maps.npz",
        frequency=frequency,
        work=accumulated / 60,
        magnitude=magnitude / 60,
        sources=source,
    )
