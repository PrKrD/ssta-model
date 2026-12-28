"""Read-only historical half-square accounting. No alternative trace is advanced."""

from collections import defaultdict
from unittest.mock import patch

import numpy as np
import xarray as xr

from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.core.preview import diffusion_stepper

from . import connectivity_pair as p

HALF = 43200


def check(residual, scale):
    relative = abs(residual) / max(1.0, scale)
    if not relative <= 1e-10:
        raise ValueError((residual, scale, relative))
    return relative


def parts(x):
    return [
        float(x.sum()),
        float(x[x > 0].sum()),
        float(x[x < 0].sum()),
        float(abs(x).sum()),
    ]


def transport(g, t, q, rate):
    """Rates on packed internal faces, open faces and core cells respectively."""
    i = ~g.open
    left, right = t[g.left[i]], t[g.right[i]]
    jump = right - left
    mid = (left + right) / 2
    work = g.flux[i] * (q[i] - mid) * jump
    cell = t[g.open_cell]
    outward = g.outward
    flux = -outward * q[g.open] * cell
    edge = outward * cell**2 / 2
    div = g.divergence * t * t
    direct = t * g.volume * rate
    check(
        direct.sum() - work.sum() - flux.sum() - edge.sum() - 0.5 * div.sum(),
        abs(direct).sum() + abs(work).sum() + abs(div).sum() + abs(flux).sum(),
    )
    check(
        (g.flux[i] * mid * jump).sum() + 0.5 * div.sum() - edge.sum(),
        abs(g.flux[i] * mid * jump).sum() + abs(div).sum() + abs(edge).sum(),
    )
    # Zero subsurface anomaly; this is a simultaneous identity, not a split sum.
    check(
        (0.5 * div - np.maximum(g.divergence, 0) * t * t + 0.5 * abs(div)).sum(),
        abs(div).sum(),
    )
    return (
        work,
        dict(
            import_work=np.where(outward < 0, flux, 0),
            export_work=np.where(outward > 0, flux, 0),
            edge=edge,
        ),
        div,
    )


def implicit(s, old, new, atm, ek, dt):
    """CN midpoint physical terms on shared thermal DOFs, or instantaneous for dt=0."""
    g = s.geometry
    x = g.reduce(old, s.native_mass) / g.mass
    y = g.reduce(new, s.native_mass) / g.mass
    m = (x + y) / 2
    diff = -g.exchange(m)
    face = -g.conductance * (m[g.left] - m[g.right]) ** 2
    check(m @ diff - face.sum(), abs(face).sum() + abs(m * diff).sum())
    terms = dict(
        diffusion=diff,
        damping=-s.gamma * g.area * m / s.rho_cp,
        up=-s.additional_mass_rate * m,
        atmosphere=g.reduce(atm, s.native_area) / s.rho_cp,
        ekman=g.reduce(np.where(np.isfinite(ek), ek, 0.0), s.native_area) / s.rho_cp,
    )
    if dt:
        terms["solver"] = g.mass * (y - x) / dt - sum(terms.values())
    return {k: v * m for k, v in terms.items()}, face, x, y


def solver(item):
    data = item["data"]
    e = item["exchange"]
    s = diffusion_stepper(
        item["geometry"],
        data,
        16.072239642825945,
        1000,
        np.where(e["supported"], e["lambda"], 0.0),
    )
    s.method = "crank_nicolson"
    s.rtol = 1e-14
    return s


def energy(s, t):
    return 0.5 * s.native_mass @ (t.ravel()[s.geometry.active] ** 2)


def isolated(
    data, g, s, start, expected, month, offset, previous, following, atm, ek, source
):
    """One and only one retained half-day. Instrument RHS without altering returned values."""
    ledger = defaultdict(float)
    rhs = g.rhs
    solve = s.step
    n = int(np.ceil(21600 / (0.25 / g.absolute_rate.max())))
    dt = 21600 / n
    pending = []
    count = 0

    def observe(t, boundary, order=2):
        nonlocal count
        a, info = rhs(t, boundary, order)
        work, opened, div = transport(g, t, g._q, a)
        f = dt / 2
        ledger["mc"] += f * work.sum()
        ledger["mc_abs"] += f * abs(work).sum()
        for k, v in opened.items():
            ledger[k] += f * v.sum()
        ledger["divergence"] += f * div.sum()
        ledger["internal_midpoint"] += f * (opened["edge"].sum() - 0.5 * div.sum())
        ledger["rk2" if pending else "rk1"] += f * (t * g.volume) @ a
        if pending:
            ledger["remainder"] += dt**2 / 8 * (g.volume @ ((pending.pop() - a) ** 2))
        else:
            pending.append(a)
        count += 1
        return a, info

    def cn(old, forcing, seconds):
        new, info = solve(old, forcing, seconds)
        terms, _, x, y = implicit(s, old, new, atm, ek, seconds)
        for k, v in terms.items():
            ledger[k] = seconds * v.sum()
        ledger["projection"] = 0.5 * s.geometry.mass @ (x * x) - energy(s, old)
        ledger["expansion"] = energy(s, new) - 0.5 * s.geometry.mass @ (y * y)
        check(
            energy(s, new)
            - energy(s, old)
            - ledger["projection"]
            - ledger["expansion"]
            - sum(ledger[k] for k in terms),
            energy(s, new) + energy(s, old),
        )
        return new, info

    with patch.object(g, "rhs", observe), patch.object(s, "step", cn):
        end, info = advance_month(
            data,
            s,
            g,
            start,
            atm,
            month,
            previous,
            following,
            scheme="c2",
            max_days=0.5,
            ekman=ek,
            start_seconds=offset,
            stop_seconds=offset + HALF,
            prescribed_sources=source,
        )
    np.testing.assert_array_equal(end, expected)
    assert not pending and count == 4 * n and info["advection_substeps"] == 2 * n
    a = sum(
        ledger[k]
        for k in ["mc", "import_work", "export_work", "divergence", "internal_midpoint"]
    )
    check(a - ledger["rk1"] - ledger["rk2"], sum(abs(v) for v in ledger.values()))
    total = a + sum(
        ledger[k]
        for k in [
            "remainder",
            "diffusion",
            "up",
            "damping",
            "atmosphere",
            "ekman",
            "projection",
            "expansion",
            "solver",
        ]
    )
    delta = energy(s, end) - energy(s, start)
    err = check(delta - total, sum(abs(v) for v in ledger.values()))
    return dict(
        ledger,
        delta=delta,
        residual=delta - total,
        relative=err,
        offset=offset,
        dt=dt,
        steps=2 * n,
        cfl=info["advection_max_absolute_face_CFL"],
        linear=info["solver_relative_residual"],
    )


def dense(h, item, g, provider, source, out):
    s = solver(item)
    for i in [1, 13]:
        month = p.MONTHS[i - 1]

        def before(case):
            return p.field(
                p.B / case / h / p.MONTHS[i - 2] / "states.nc"
                if i > 1
                else p.B / f"initial_{h}.nc"
            )

        previous = before("control")
        following = p.field(p.B / "control" / h / month / "states.nc")
        atm, ek = provider(i)
        zero = source(i)
        assert not np.any(next(iter(zero.values()))[item["data"]["active"]])
        with xr.open_dataset(p.B / "B0" / h / month / "states.nc") as ds:
            times = ds.elapsed_seconds.values
            states = ds.temperature_anomaly.values
        np.testing.assert_array_equal(times, np.arange(59 if i == 1 else 57) * HALF)
        np.testing.assert_array_equal(states[0], before("B0"))
        rows = []
        for j, t in enumerate(times[:-1]):
            rows.append(
                isolated(
                    item["data"],
                    g,
                    s,
                    states[j].copy(),
                    states[j + 1],
                    month,
                    int(t),
                    previous,
                    following,
                    atm,
                    ek,
                    zero,
                )
            )
        check(
            sum(z["delta"] for z in rows)
            - energy(s, states[-1])
            + energy(s, states[0]),
            sum(abs(z["delta"]) for z in rows),
        )
        p.save(out / f"{h}_{month}.json", rows)
        print(h, month, len(rows), flush=True)
