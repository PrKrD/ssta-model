"""A04c packed regional ABA, with separate physical and cut flux ledgers."""

from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from ssta_model.core.higher_order_coupling import schedule

from .regional_mesh import MC, verify

HALF = 43200
CP = 1025 * 3990
GAMMA = 16.072239642825945


def interpolate(history, t):
    if not 0 <= t <= HALF * (len(history) - 1):
        raise ValueError("outside history")
    j = min(int(t // HALF), len(history) - 2)
    f = t / HALF - j
    return (1 - f) * history[j] + f * history[j + 1]


def restrict(z, x):
    return np.bincount(z.group, z.v * x, minlength=len(z.ids)) / z.pv


def diffusion(g, size):
    i, j = g.i[g.both], g.j[g.both]
    k = g.f[g.both]
    a = g.cell[g.cut]
    return coo_matrix(
        (np.r_[k, k, -k, -k, g.f[g.cut]], (np.r_[i, j, i, j, a], np.r_[i, j, j, i, a])),
        shape=(size, size),
    ).tocsr()


class Stepper:
    def __init__(self, z, c, refine):
        self.z = z
        self.dt = HALF // refine
        self.count = max(6, int(np.ceil(21600 * z.rate.max() / 0.25)))
        self.sub = self.dt / (2 * self.count)
        self.cfl = z.rate.max() * self.sub
        assert self.cfl <= 0.25
        e, g = z.e, z.g
        self.ctrl = c.control[:, e.pair].mean(1)
        self.ghost = e.local < 0
        self.exterior = c.hist[:, e.ghost[self.ghost]]
        self.inflow = e.real & (e.f * e.sign < 0)
        self.cut = c.hist[:, g.external[g.cut]]
        self.damp = z.area * GAMMA / CP
        self.up = np.maximum(z.div, 0)
        self.atm = z.area * c.atm[z.par] / CP
        self.ek = z.area * c.ek[z.par] / CP
        for a, b in [(self.atm, c.atm), (self.ek, c.ek)]:
            verify(
                np.bincount(z.group, a),
                b[z.ids] * c.area[z.ids] / CP,
                np.bincount(z.group, abs(a)),
            )
        self.lap = diffusion(g, len(z.v))
        self.loss = self.lap + diags(self.damp + self.up)
        self.system = diags(z.v / self.dt) + self.loss * 0.5
        self.solve = splu(self.system.tocsc()).solve
        self.stiff = (self.dt * self.loss.diagonal() / z.v).max()
        self.bound = 0.0
        self.linear = 0.0

    def adv(self, x, t):
        z = self.z
        e = z.e
        st = x[e.local]
        st[self.ghost] = interpolate(self.exterior, t)
        u, left, r = st
        q = u + np.sign(e.f) * 0.5 * MC(u - left, r - u)
        q[self.inflow] = (
            (1 - t / (56 * HALF)) * self.ctrl[0] + t / (56 * HALF) * self.ctrl[1]
        )[(e.f * e.sign < 0)[e.real]]
        f = e.f * q
        rate = (z.scatter(-f, f) + z.div * x) / z.v
        mask = e.both
        a, b = x[e.i[mask]], x[e.j[mask]]
        work = dict(
            mc=np.sum(e.f[mask] * (q[mask] - (a + b) / 2) * (b - a)),
            midpoint=np.sum(e.f[mask] * (a + b) / 2 * (b - a)),
            divergence=z.div @ (x * x),
        )
        heat = dict(divergence=z.div @ x)
        for key, sel in [("open", e.real), ("cut", e.cut)]:
            y = -e.sign[sel] * f[sel]
            heat[key] = y.sum()
            work[key] = y @ x[e.cell[sel]]
        direct = (z.v * rate) @ x
        self.bound = max(
            self.bound,
            verify(
                direct,
                sum(work.values()),
                abs(z.v * rate * x).sum() + sum(map(abs, work.values())),
            ),
            verify(
                z.v @ rate,
                sum(heat.values()),
                abs(z.v * rate).sum() + sum(map(abs, heat.values())),
            ),
        )
        return rate, work, heat

    def cn(self, x, t):
        dt = self.dt
        z = self.z
        g = z.g
        outside = interpolate(self.cut, t + dt / 2)
        cell = g.cell[g.cut]
        cut = np.bincount(cell, g.f[g.cut] * outside, minlength=len(x))
        rhs = z.v / dt * x - 0.5 * (self.loss @ x) + self.atm + self.ek + cut
        y = self.solve(rhs)
        err = np.linalg.norm(self.system @ y - rhs) / max(1, np.linalg.norm(rhs))
        if not err <= 1e-12:
            raise ValueError(err)
        self.linear = max(self.linear, err)
        m = (x + y) / 2
        transfer = g.f[g.cut] * (outside - m[cell])
        diff = -g.f[g.both] @ ((m[g.i[g.both]] - m[g.j[g.both]]) ** 2)
        residual = z.v * (y - x) / dt + self.loss @ m - self.atm - self.ek - cut
        terms = dict(
            atmosphere=self.atm,
            ekman=self.ek,
            damping=-self.damp * m,
            up=-self.up * m,
            solver=residual,
        )
        work = {k: v @ m for k, v in terms.items()} | dict(
            diffusion=diff, diffusive_cut=transfer @ m[cell]
        )
        heat = {k: v.sum() for k, v in terms.items()} | dict(
            diffusion=0.0, diffusive_cut=transfer.sum()
        )
        return y, work, heat

    def advance(self, x, offset):
        v = self.z.v
        work = defaultdict(float)
        heat = defaultdict(float)
        stages = np.zeros(2)
        old = x

        def add(factor, w, h):
            for k, a in w.items():
                work[k] += factor * a
            for k, a in h.items():
                heat[k] += factor * a

        for op, duration, start in schedule("ABA", self.dt, offset):
            if op == "B":
                x, w, h = self.cn(x, start)
                add(duration, w, h)
            else:
                dt = self.sub
                for j in range(self.count):
                    time = start + j * dt
                    a, w, h = self.adv(x, time)
                    add(dt / 2, w, h)
                    stages[0] += dt / 2 * sum(w.values())
                    b, w, h = self.adv(
                        x + dt * a,
                        start + (j + 1) * dt
                        if j + 1 < self.count
                        else start + duration,
                    )
                    add(dt / 2, w, h)
                    stages[1] += dt / 2 * sum(w.values())
                    work["remainder"] += dt**2 / 8 * (v @ ((a - b) ** 2))
                    x = x + dt / 2 * (a + b)
        record = dict(
            end=offset + self.dt,
            stage1=stages[0],
            stage2=stages[1],
            linear=self.linear,
            face=self.bound,
        )
        for prefix, ledger, delta in [
            ("E", work, v @ ((x - old) * (x + old)) / 2),
            ("T", heat, v @ (x - old)),
        ]:
            err = delta - sum(ledger.values())
            scaled = verify(err, 0, sum(map(abs, ledger.values())) + abs(delta))
            record.update({prefix + "_" + k: a for k, a in ledger.items()})
            record.update(
                {
                    prefix + "_delta": delta,
                    prefix + "_residual": err,
                    prefix + "_scaled": scaled,
                }
            )
        return x, record
