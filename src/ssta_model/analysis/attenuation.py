"""A04a controlled periodic finite-volume benchmarks (SI units, y south)."""

import numpy as np
from scipy.sparse import coo_matrix

from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.core.higher_order_coupling import schedule
from ssta_model.physics.advection import TransportGrid
from ssta_model.physics.horizontal_diffusion import DiffusionGeometry
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms

DAY = 86400
EMPTY = (np.empty(0),)
AUDIT = np.array(
    [
        [0.000205, 0.000209, 0.178297, 0.793527],
        [0.429776, 0.430161, 0.896733, 0.987294],
        [0.949751, 0.949774, 0.993951, 0.999290],
        [0.997097, 0.997097, 0.999657, 0.999959],
    ]
)


def check(a, b, tol=1e-10):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol, equal_nan=False)


def ring(shape, dx, u, kernel=None, legacy=False, section=1.0):
    make = MaskedMUSCL.legacy if legacy else MaskedMUSCL.idealized
    return make(
        np.full(shape, float(dx * section)),
        np.ones(shape, bool),
        np.full(shape, float(u * section)),
        np.zeros(shape),
        kernel=kernel,
    )


def reproduce(kernel):
    rows = []
    for dx, h, col in [
        (40, 6, 0),
        (40, 3, 1),
        (20, 6, 2),
        (10, 6, 3),
        (20, 3, None),
        (10, 3, None),
    ]:
        for i, w in enumerate([160, 320, 640, 1280]):
            x = np.cos(
                2 * np.pi * np.arange(256) * dx / w + np.arange(8)[:, None] * np.pi / 8
            )
            for backend, k, legacy in [
                ("numpy", None, False),
                ("C", kernel, False),
                ("legacy", None, True),
            ]:
                g = ring(x.shape, dx * 1000, 0.1, k, legacy)
                t = x.copy()
                residual = 0.0
                for _ in range(720 // h):
                    t, d = g.step(t, h * 3600, lambda _: EMPTY)
                    residual = max(residual, d["relative_budget_residual"])
                assert residual < 1e-10
                if backend == "numpy":
                    expected = t
                check(t, expected, 1e-11)
                r = t.var(1) / x.var(1)
                if col is not None:
                    check(r.mean(), AUDIT[i, col], 5.1e-7)
                rows.append(
                    dict(
                        dx=dx,
                        wave=w,
                        h=h,
                        backend=backend,
                        retention=r.mean(),
                        phases=r.tolist(),
                        dt=d["dt_seconds"],
                        steps=d["substeps"] * (720 // h),
                        cfl=d["max_absolute_face_CFL"],
                        residual=residual,
                        max_difference=abs(t - expected).max(),
                    )
                )
    return rows


def diffusion(shape, dx, dy, kappa):
    """Identity volume mapping; periodic Cartesian conductances, x line preconditioner."""
    n = np.prod(shape)
    ids = np.arange(n).reshape(shape)
    area = np.full(shape, float(dx * dy))
    edges = []
    for axis, h in [(1, dx), (0, dy)]:
        edges.append(
            (
                ids.ravel(),
                np.roll(ids, -1, axis).ravel(),
                np.full(n, kappa * dx * dy / h**2),
            )
        )
        if shape[0] == 1 or dy == 1:
            break

    def matrix(edges):
        i, j, g = map(np.concatenate, zip(*edges, strict=True))
        return coo_matrix(
            (np.r_[g, g, -g, -g], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(n, n)
        ).tocsr()

    geo = DiffusionGeometry(
        shape,
        ids.ravel(),
        ids.ravel(),
        area.ravel(),
        area.ravel(),
        matrix(edges),
        matrix(edges[:1]),
        *map(np.concatenate, zip(*edges, strict=True)),
    )
    return DiffusionStepper(
        geo, np.ones(shape), area, 1025, 3990, 0, rtol=1e-14, method="crank_nicolson"
    )


class Periodic(TransportGrid):
    """Sum both periodic packed directional RHSs before each production RK stage."""

    def __init__(self, shape, dx, dy, u, v, kernel):
        self.x = ring(shape, dx, u, kernel, section=dy)
        self.y = ring(shape[::-1], dy, v, kernel, section=dx) if v else None
        self.shape = shape
        self.volume = self.x.volume
        self.absolute_rate = self.x.absolute_rate + (
            self.y.absolute_rate[0] if v else 0
        )
        self.inward_rate = self.absolute_rate / 2
        self.first = None
        self.stage1 = self.stage2 = self.remainder = 0.0

    def rhs(self, t, boundary, order=2):
        a, b = self.x.rhs(t, boundary)
        if self.y:
            y = self.y.rhs(t.reshape(self.shape).T.ravel(), boundary)[0]
            a += y.reshape(self.shape[::-1]).T.ravel()
        # Save stage work per unit total volume. Same substep throughout each case.
        if self.first is None:
            self.stage1 += np.dot(t, a)
            self.first = a
        else:
            self.stage2 += np.dot(t, a)
            diff = self.first - a
            self.remainder += np.dot(diff, diff)
            self.first = None
        return a, b


def face_work(g, t):
    q = g.reconstructed_faces(t, EMPTY)
    left, r = t[g.left], t[g.right]
    midpoint = (left + r) / 2
    donor = t[g.donor]
    work = g.flux * (q - midpoint) * (r - left)
    up = g.flux * (donor - midpoint) * (r - left)
    check(up, -abs(g.flux) * (r - left) ** 2 / 2)
    scale = max(1.0, abs(work).sum(), abs(up).sum())
    check((np.dot(t * g.volume, g.rhs(t, EMPTY)[0]) - work.sum()) / scale, 0)
    west, east, *_ = g.slope_neighbours
    center = (t[east] - t[west]) / 2
    limited = abs(g.monotonized_central(t - t[west], t[east] - t) - center) > 1e-12
    return dict(
        mc=work.sum(),
        donor=up.sum(),
        positive=int((work > 1e-12).sum()),
        limited=limited.mean(),
        midpoint=0.0,
    )


def bounded():
    core = np.array([[False, True, True, True, False]])
    one = np.ones(core.shape)
    g = MaskedMUSCL.idealized(one, core, np.array([[2.0, 3.0, 1.0, 2.0, 0.0]]), 0 * one)
    t = np.array([0.5, 1.0, -0.25])
    b = (np.array([1.5, 0.0]),)
    q = g.reconstructed_faces(t, b)
    p = paired_exchange(g, one, one)
    rate = g.rhs(t, b)[0] - p["lambda"][core] * t
    for z in temperature_forms(g, t, q):
        check(rate, z)
    i = ~g.open
    left, r = t[g.left[i]], t[g.right[i]]
    internal = np.sum(g.flux[i] * (q[i] - (left + r) / 2) * (r - left))
    a = t[g.open_cell]
    boundary = np.sum(g.outward * (a * a / 2 - a * q[g.open]))
    base = -np.dot(abs(g.divergence), t * t) / 2
    check(internal + boundary + base, t @ rate)
    return dict(
        internal=internal,
        boundary=boundary,
        vertical=base,
        total=t @ rate,
        D=g.divergence.tolist(),
        q=q.tolist(),
    )


def evolve(x, dx, dy, u, v, kappa, seconds, outer, kernel, order="ABA"):
    grid = Periodic(x.shape, dx, dy, u, v, kernel)
    solver = diffusion(x.shape, dx, dy, kappa) if kappa else None
    zero = np.zeros_like(x)
    t = x.copy()
    steps = dt = cfl = cn = linear = heat = 0.0
    calls = solves = 0
    assert seconds % outer == 0
    for _ in range(int(seconds // outer)):
        for kind, h, _ in schedule(order, outer, 0):
            old = t
            if kind == "A" and (u or v):
                y, b = grid.advance(t.ravel(), h, lambda _: EMPTY, "muscl", cfl=0.25)
                t = y.reshape(x.shape)
                steps += b["substeps"]
                calls += 1
                dt = b["dt_seconds"]
                cfl = b["max_absolute_face_CFL"]
                assert cfl <= 0.25 + 1e-14
            elif kind == "B" and solver:
                t, b = solver.step(t, zero, h)
                solves += 1
                linear = max(linear, b["solver_relative_residual"])
                g = solver.geometry
                m = ((t + old) / 2).ravel()
                loss = g.conductance @ ((m[g.left] - m[g.right]) ** 2)
                check((m @ g.exchange(m) - loss) / max(1.0, loss), 0)
                cn -= h * loss / grid.volume.sum()
            else:
                continue
            heat = max(heat, abs((t - old).mean()))
    drift = (t - x).mean()
    assert max(heat, abs(drift)) <= 1e-10
    e1 = grid.stage1 * dt / (2 * x.size)
    e2 = grid.stage2 * dt / (2 * x.size)
    rem = grid.remainder * dt**2 / (8 * x.size)
    change = ((t - x) * (t + x)).mean() / 2
    check(change, e1 + e2 + rem + cn)
    out = dict(
        dt=dt,
        steps=int(steps),
        calls=calls,
        call_s=seconds / calls if calls else None,
        cfl=cfl,
        solves=solves,
        cn_s=seconds / solves if solves else None,
        linear=linear,
        heat_K_m3=drift * grid.volume.sum(),
        max_stage_drift=heat,
        E1=e1,
        E2=e2,
        remainder=rem,
        CN=cn,
        dE=change,
    )
    for name, g, z in [("x", grid.x, x), ("y", grid.y, x.T)]:
        if g is not None and g.flux.size:
            out[name] = face_work(g, z.ravel())
    return t, out


def sinc(z):
    """Mean of exp(i z s), -1/2 <= s <= 1/2, checked by quadrature."""
    nodes, w = np.polynomial.legendre.leggauss(32)
    answer = np.sinc(z / (2 * np.pi))
    check(answer, np.cos(np.asarray(z)[..., None] * nodes / 2) @ w / 2)
    return answer


def gradient(t, dx, dy):
    return np.sqrt(
        sum(
            np.mean((np.diff(z, axis=-1, append=z[..., :1]) / h) ** 2)
            for z, h in [(t, dx), (t.T, dy)]
            if h != 1
        )
    )


def errors(x, t, ref, dx, dy):
    diff = t - ref
    f = np.fft.fft2(t) / t.size
    check(np.sum(abs(f) ** 2), np.mean(t * t))
    grad = gradient(t, dx, dy)
    g0 = gradient(x, dx, dy)
    return dict(
        rms=np.sqrt(np.mean(diff**2)),
        maximum=abs(diff).max(),
        peak=t.max(),
        exact_peak=ref.max(),
        gradient=grad,
        gradient_exact=gradient(ref, dx, dy),
        gradient_retention=grad / g0 if g0 > 1e-12 else None,
    )


def mode(dx, wave, u, days, kappa, h, kernel, order="ABA", stress=False):
    """dx, wavelength in km; h is outer hours. Each row a separate phase."""
    n = 2560 // dx
    count = 2560 // wave
    assert n * dx == 2560 and count * wave == 2560 and n >= 2 * count
    k = 2 * np.pi / (wave * 1000)
    ds = dx * 1000
    seconds = days * DAY
    phase = np.arange(8)[:, None] * np.pi / 8
    angle = k * ds * (np.arange(n) + 0.5) + phase
    amp = sinc(k * ds)
    x = amp * np.cos(angle)
    physical = np.exp(-kappa * k * k * seconds)
    ref = amp * physical * np.cos(angle - k * u * seconds)
    t, row = evolve(x, ds, 1, u, 0, kappa, seconds, h * 3600, kernel, order)
    for width in (80, 160, 320, 640):
        for label, z in [("initial", x), ("final", t), ("exact", ref)]:
            grouped = z.reshape(8, -1, width // dx).mean(2)
            row[f"{label}_{width}"] = grouped.var(1).mean()
            if label != "final":
                decay, shift = (
                    (physical, k * u * seconds) if label == "exact" else (1.0, 0.0)
                )
                arg = k * width * 1000
                direct = (
                    np.sinc(arg / (2 * np.pi))
                    * decay
                    * np.cos(arg * (np.arange(grouped.shape[1]) + 0.5) + phase - shift)
                )
                check(grouped, direct)
    row.update(
        dx=dx,
        wave=wave,
        cells=wave / dx,
        u=u,
        days=days,
        kappa=kappa,
        h=h,
        order=order,
        crossings=u * seconds / 2560000,
        stress=stress or wave / dx <= 3,
        physical=physical**2,
        exact_amplitude=amp * physical,
        **errors(x, t, ref, ds, 1),
    )
    if kappa:
        rate = 4 * kappa * np.sin(k * ds / 2) ** 2 / ds**2
        a = rate * row["cn_s"] / 2
        gain = (1 - a) / (1 + a)
        row.update(
            rate=rate,
            semi=np.exp(-2 * rate * seconds),
            gain=gain,
            cn_symbol=gain ** (2 * row["solves"]),
        )
        if not u:
            row["solver_error"] = abs(t - x * gain ** row["solves"]).max()
            check(t, x * gain ** row["solves"])
    ny = n == 2 * count
    var = x.var(1)
    ok = var > 1e-12
    z = np.fft.rfft(t, axis=1)[:, count] / n
    ze = np.fft.rfft(ref, axis=1)[:, count] / n
    power = abs(z) ** 2 * (1 if ny else 2)
    retention = t.var(1)[ok] / var[ok]
    fundamental = power[ok] / var[ok]
    r = retention.mean()
    row.update(
        retention=r,
        fundamental=fundamental.mean(),
        harmonics=(retention - fundamental).mean(),
        amplitude=(abs(z[ok]) * (1 if ny else 2)).mean(),
        phase_ratios=[
            float(b / a) if a > 1e-12 else None
            for a, b in zip(var, t.var(1), strict=True)
        ],
    )
    if not ny and r > 1e-12 and physical**2 > 1e-12 and min(abs(z)) > 1e-8:
        offsets = np.angle(z * np.conj(ze))
        row.update(
            phase=np.angle(np.exp(1j * offsets).mean()), phase_by_ring=offsets.tolist()
        )
    if not kappa and not ny and r > 1e-12:
        row["equivalent"] = -np.log(r) / (2 * k * k * seconds)
    if not ny and physical**2 > 1e-12:
        row["excess"] = physical**2 - r
    return row


def patch_reference(name, dx, dy, u, v, kappa, seconds):
    length = 960000

    def wave(axis, m):
        h, speed = [(dx, u), (dy, v)][axis]
        z = (np.arange(length // h) + 0.5) * h - speed * seconds
        k = 2 * np.pi * np.atleast_1d(m) / length
        return (
            np.exp(1j * k[:, None] * z)
            * (sinc(k * h) * np.exp(-kappa * k * k * seconds))[:, None]
        )

    ones = np.ones((length // dy, 1))
    if name == "smooth":
        return (np.exp(0.3j) * wave(1, 1).T * wave(0, 2)).real
    if name == "mixed":
        return ones @ (wave(0, 2) + 0.5 * wave(0, 6)).real
    if name == "constant":
        return np.ones((length // dy, length // dx))
    m = np.arange(1, 65)
    sigma = 20000 if name == "narrow" else 80000
    weight = np.exp(-0.5 * (2 * np.pi * m * sigma / length) ** 2)
    if name == "gaussian":

        def bell(axis):
            return (
                np.sqrt(2 * np.pi)
                * sigma
                / length
                * (1 + 2 * (weight * (-1.0) ** m) @ wave(axis, m).real)
            )

        return np.outer(bell(1), bell(0))
    return ones @ ((4 / np.pi * (m % 2) * weight / m) @ wave(0, m).imag)[None, :]


def aggregate(t, hx, hy):
    return t.reshape(12, 80000 // hy, 12, 80000 // hx).mean((1, 3))


def patch(name, dx, dy, u, v, kappa, h, kernel):
    hx, hy = dx * 1000, dy * 1000

    def exact(a, b, s):
        return patch_reference(name, a, b, u, v, kappa, s)

    seconds = 30 * DAY
    x = exact(hx, hy, 0)
    ref = exact(hx, hy, seconds)
    check(aggregate(x, hx, hy), exact(80000, 80000, 0))
    check(aggregate(ref, hx, hy), exact(80000, 80000, seconds))
    t, row = evolve(x, hx, hy, u, v, kappa, seconds, h * 3600, kernel)
    common = aggregate(t, hx, hy)
    target = aggregate(ref, hx, hy)
    row.update(
        name=name,
        dx=dx,
        dy=dy,
        u=u,
        v=v,
        kappa=kappa,
        h=h,
        days=30,
        crossings=[u * 2.7, v * 2.7],
        variance=t.var(),
        exact_variance=ref.var(),
        common=common.var(),
        common_exact=target.var(),
        common_rms=np.sqrt(np.mean((common - target) ** 2)),
        **errors(x, t, ref, hx, hy),
    )
    if name == "constant":
        check(t, x, 1e-12)
    else:
        row["retention"] = t.var() / x.var()
        idx = (1, 2) if name == "smooth" else (0, 2 if name == "mixed" else 1)

        def coeff(z, idx=idx):
            return np.fft.fft2(z)[idx] / z.size

        z = coeff(t)
        if min(abs(z), abs(coeff(ref))) > 1e-8 and min(ref.var(), t.var()) > 1e-12:
            row.update(
                phase=np.angle(z * np.conj(coeff(ref))),
                amplitude=2 * abs(z),
                exact_amplitude=2 * abs(coeff(ref)),
                fundamental=abs(z / coeff(x)) ** 2,
                other_power=t.var() - 2 * abs(z) ** 2,
            )
        if name in ["narrow", "broad"]:
            for label, f in [("initial", x), ("final", t), ("exact", ref)]:
                row[label + "_width_km"] = 2 * dx / abs(np.roll(f, 1, 1) - f).max()
        if name == "gaussian":
            row["centroid_error_km"] = [
                -960 * np.angle(coeff(t, i) / coeff(ref, i)) / (2 * np.pi)
                for i in [(0, 1), (1, 0)]
            ]
    return row, np.stack([x, t, ref])


def matrix(plan, kernel):
    cases = set()
    for dx in plan["dx_km"]:
        for w in plan["wave_km"]:
            if w < 2 * dx:
                continue
            for u, k in [(0.1, 0), (0, 1000), (0.1, 1000)]:
                for h in [12, 6, 3]:
                    cases.add((dx, w, u, 30, k, h, "ABA"))
            if dx == 10:
                cases.add((dx, w, 0.1, 30, 0, 1.5, "ABA"))
            if dx == 40:
                cases.add((dx, w, 0.1, 30, 1000, 12, "BAB"))
                cases.add((dx, w, -0.1, 30, 0, 12, "ABA"))
                for speed in plan["speed_m_s"]:
                    for days in plan["days"]:
                        cases.add((dx, w, speed, days, 0, 12, "ABA"))
    for dx, w, u, days, k, h, order in sorted(cases):
        yield mode(dx, w, u, days, k, h, kernel, order)
    yield mode(5, 10, 0, 0.5, 1000, 12, kernel, stress=True)


def patches(kernel):
    for name in ["smooth", "narrow", "broad", "mixed", "constant", "gaussian"]:
        for dx in [40, 20, 10] if name in ["smooth", "narrow"] else [40]:
            for k in [0, 1000]:
                for h in [12, 6, 3] if name in ["smooth", "narrow"] else [12]:
                    yield patch(name, dx, dx, 0.08, 0.06, k, h, kernel)
    for u, v in [(0.1, 0), (-0.1, 0), (0, 0.1), (0, -0.1), (0.08, 0.06)]:
        yield patch("smooth", 20 if u * v else 40, 40, u, v, 0, 12, kernel)
