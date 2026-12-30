"""Isolated E04g-6b numerical trials. Never an accepted production history."""

import resource
import sys
import time
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np
from e04g4d import Solver
from e04g5b import (
    CACHE,
    HEMS,
    PHASES,
    REF,
    ROOT,
    Experiment,
    GuardedHistory,
    admit,
    digest,
    endpoint,
    experimental_advance,
    read,
    rep,
    save,
)
from e04g5d import CLOCK, MONTHS, Decade, Zero, extend
from e04g6a import fingerprint
from scipy.sparse.linalg import splu

from ssta_model.services import (
    Interactive,
    ScalarGrid,
    Service,
    Thermal,
    check_solve,
    configure,
    scientific_month,
)

D = ROOT / "runs/e04g6b"
BASE = D.parent / "e04g6a" / "lS"
LIB = D.parent / "e04g3" / "lines.so"
METHODS = {
    "CG64": "ref",
    "LU64": "direct",
    "FC3": "fix3",
    "FC2": "fix2",
    "FC1": "fix1",
    "P1": "fix1",
    "P2": "fix2",
    "X1": "fix1",
    "SX1": "fix1",
}


def policy(name):
    method, clock = name.split("-")
    if method not in METHODS or clock not in ("12", "24"):
        raise ValueError("Invalid trial")
    return method, int(clock)


def health(relative, peak, mean):
    if not (0 <= relative <= 0.1 and 0 <= peak <= 100 and 0 <= mean <= 1):
        raise RuntimeError("Exploratory energy guard")


def correction(x, b, A, op, k, weight):
    previous = np.inf
    for _ in range(k):
        dx = op @ (b - A @ x)
        norm = dx @ (weight * dx)
        if not np.isfinite(norm) or norm > previous + 1e-22:
            raise RuntimeError("Noncontracting correction")
        previous = norm
        x = x + dx
    return x


class Candidate(Solver):
    def __init__(self, r, method, audit):
        super().__init__(r, METHODS[method])
        self.lib = LIB
        self.predict = method.startswith("P") or method in ("X1", "SX1")
        self.extrapolate = method in ("X1", "SX1")
        self.seed = method == "SX1"
        self.audit = audit
        self.rows = []
        self.samples = []
        self.increment = None

    def prepare(self, A, F):
        super().prepare(A, F)
        self.weight = A.diagonal()
        self.area = self.r.s.geometry.area
        self.area_sum = self.area.sum()
        if self.audit:
            self.exact = splu(
                A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0
            )

    def solve(self, A, b, **kw):
        if (
            A is not self.matrix
            or b.dtype != np.float64
            or (kw["rtol"], kw["atol"], kw["maxiter"]) != (1e-14, 0, 500)
        ):
            raise ValueError("Unexpected system")

        def apply():
            if not self.fixed:
                return super(Candidate, self).solve(A, b, **kw)
            start = time.perf_counter()
            x = kw["x0"]
            startup = self.seed and len(self.rows) < 2
            if self.predict and self.increment is not None and not startup:
                x = x + self.increment
                if self.extrapolate:
                    x = x + (self.increment - self.older)
            x = correction(x, b, A, self.op, 3 if startup else self.fixed, self.weight)
            self.elapsed = time.perf_counter() - start
            return x, 0

        x, status = apply()
        elapsed = self.elapsed
        if self.audit and not self.rows:
            costs = []
            for _ in range(7):
                y, ok = apply()
                assert not ok and np.array_equal(x, y)
                costs.append(self.elapsed)
            self.samples.append(
                [
                    self.setup,
                    costs,
                    sum(
                        v.nbytes
                        for m in (self.factor.L, self.factor.U)
                        for v in (m.data, m.indices, m.indptr)
                    )
                    + self.factor.perm_c.nbytes
                    + self.factor.perm_r.nbytes,
                ]
            )
        self.elapsed = elapsed
        if self.predict:
            if self.extrapolate:
                self.older = 0.0 if self.increment is None else self.increment
            self.increment = x - kw["x0"]
        self.mean = self.alg = self.signed = self.error = self.residual_s = 0.0
        if self.fixed or self.audit:
            t = time.perf_counter()
            res = A @ x - b
            self.alg = float(np.linalg.norm(res) / max(np.linalg.norm(b), 1e-300))
            scale = self.r.s.rho_cp / self.area_sum
            self.mean = float(abs(res) @ self.area * scale)
            self.signed = float(res @ self.area * scale)
            self.residual_s = time.perf_counter() - t
            if self.audit:
                self.error = float(abs((x - self.exact.solve(b)) / self.area).max())
        return x, status


class Measured(Thermal):
    def step(self, old, forcing, dt):
        start = time.perf_counter()
        ev = self.solver
        state, info = self.s.step(old, forcing, dt, evaluation=ev)
        relative = info["solver_relative_residual"]
        maximum = info["maximum_budget_residual_w_m2"]
        if ev.fixed:
            health(relative, maximum, ev.mean)
        else:
            check_solve(self.s, info)
        self.seconds += time.perf_counter() - start
        self.linear += ev.elapsed
        self.count += 1
        ev.rows.append(
            [
                relative,
                maximum,
                ev.mean,
                ev.signed,
                ev.alg,
                ev.error,
                ev.residual_s,
                ev.elapsed,
                info["solver_iterations"],
            ]
        )
        if ev.audit:
            g = self.s.geometry
            x = g.reduce(old, self.s.native_mass) / g.mass
            y = g.reduce(state, self.s.native_mass) / g.mass
            mid = (x + y) / 2
            cp = self.s.rho_cp
            src = g.reduce(forcing, self.s.native_area)
            loss = self.s.gamma * g.area * mid
            ob = (
                0 * mid
                if self.s.additional_rate is None
                else cp * self.s.additional_mass_rate * mid
            )
            flux = g.exchange(mid) * cp
            change = cp * g.mass * (y - x) / dt
            defect = change + flux + loss + ob - src
            np.testing.assert_allclose(maximum, np.max(abs(defect / g.area)), atol=1e-8)
            ev.energy += dt * np.array(
                [
                    change.sum(),
                    src.sum(),
                    loss.sum(),
                    ob.sum(),
                    flux.sum(),
                    abs(flux).sum(),
                    defect.sum(),
                    abs(defect).sum(),
                ]
            )
        return state, info


def run(tag):
    block, name = tag[0], tag[1:]
    scientific = name == "S"
    method, hours = policy("LU64-12" if scientific else name)
    audit = block in "uvd"
    if not __debug__ or scientific and block not in "abw":
        raise ValueError("Invalid service")
    first, last = {
        "u": (25, 25),
        "d": (25, 25),
        "v": (31, 31),
        "a": (1, 12),
        "b": (1, 12),
        "l": (1, 60),
        "w": (1, 1),
    }[block]
    root = D / tag
    root.mkdir()
    target = 0.5
    service = Service.SCIENTIFIC if scientific else Service.INTERACTIVE
    start = time.perf_counter()
    cpu = time.process_time()
    admission, rs, f = admit(CACHE)
    history = GuardedHistory(root, admission, rs, f, annual=True)
    forcing = {h: extend(h, rs["L0", h].forcing_provider) for h in HEMS}
    exp = Experiment("D")
    exp.solver = METHODS[method]
    identity = exp.identity()
    identity["artifacts"]["lines.so"] = digest(LIB)
    assert (
        digest(LIB)
        == "cb204667faf95e9d187e416f53a431c49602f39101c3a8daea3f44711272f4cd"
    )
    for file in (
        "e04g5a.py",
        "e04g5b.py",
        "e04g5c.py",
        "e04g5d.py",
        "e04g6a.py",
        "e04g6b.py",
    ):
        identity["artifacts"][file] = digest(Path(__file__).with_name(file))
    cases = {}
    runners = {}
    pins = {}
    current = {}
    for h in HEMS:
        for p in PHASES:
            base = rs[p, h]
            case = replace(base.case, days=hours / 24, clock=CLOCK)
            r = Decade(
                ROOT,
                {},
                base.item,
                h,
                control=base.control,
                days=case.days,
                configuration_path=rep.b.CONFIG,
                forcing_provider=forcing[h],
                months=MONTHS,
                prescribed_source_provider=None
                if base.control
                else Zero(base.data["active"]),
                b_case=case,
                sites=rep.sites(base.data, h),
            )
            key = p + "/" + h
            cases[key] = r.effective_case()
            assert cases[key] == dict(
                history.identity["cases"][key],
                days=case.days,
                clock=CLOCK,
                forcing_identity=forcing[h].identity,
            )
            configure(r, service)
            if audit and not r.control:
                g = r.data
                r.grid = ScalarGrid(
                    g["area"] * g["H"],
                    g["core"],
                    g["east"],
                    g["south"],
                    kernel=r.grid.kernel,
                    connectivity=r.grid.connectivity,
                )
                r.grid._bins = np.empty(2 * len(r.grid.active))
                r.grid.accumulated = np.zeros(4)
            if not r.control:
                r.grid.advance = partial(experimental_advance, r.grid, target)
            ev = exp.trial(r)
            if not scientific:
                ev = Candidate(r, method, audit)
            ev.experimental_cfl = target
            ev.primary_clock = True

            runners[p, h] = r, ev
            path = REF / f"initial_{h}.nc"
            pins[str(path.relative_to(ROOT))] = digest(path)
            current[p, h] = endpoint(path)
            if audit:
                k = f"{p}/{h}/{MONTHS[first - 1]}"
                current[p, h] = np.load(BASE / (k + ".npy"))
                pins[k] = fingerprint(current[p, h])
                assert pins[k] == read(BASE / "result.json")["records"][k]["state"]
    trial = dict(
        inputs=history.identity,
        cases=cases,
        identity=identity,
        service=service.value,
        method=name,
        first=first,
        last=last,
        hours=hours,
        target=target,
        initial=pins,
    )
    save(root / "trial.json", trial)

    sessions = {}
    if not scientific:
        for k, (r, ev) in runners.items():
            sim = Interactive(r, ev, current[k])
            sim.index = first - 1
            sim.thermal = Measured(r, ev)
            sessions[k] = sim
    setup = time.perf_counter() - start
    records = {}
    burst = []
    latency = []
    memory = []
    for i in range(first, last + 1):
        for h in HEMS:
            before = current["L_control", h]
            for p in PHASES:
                r, ev = runners[p, h]
                initial = current[p, h]
                cb, ca = (
                    (None, None) if r.control else (before, current["L_control", h])
                )
                if block == "d" and not r.control:
                    prior = D / ("uLU64-" + str(hours))
                    donor_key = f"L_control/{h}/{MONTHS[i]}"
                    ca = np.load(prior / (donor_key + ".npy"))
                    assert (
                        fingerprint(ca)
                        == read(prior / "result.json")["records"][donor_key]["state"]
                    )
                key = f"{p}/{h}/{MONTHS[i]}"
                dense = i == 1 and not r.control
                obs = {}

                def observe(j, x):
                    obs[str(j)] = fingerprint(x)

                tick = time.perf_counter()
                if scientific:
                    end, row = scientific_month(
                        r, ev, i, initial, cb, ca, observe=observe if dense else None
                    )
                else:
                    sim = sessions[p, h]
                    thermal = sim.thermal
                    t0, l0, n0 = thermal.seconds, thermal.linear, thermal.count
                    ev.rows = []
                    ev.energy = np.zeros(8)
                    ev.increment = None
                    sim.begin(i, cb, ca)
                    prep = time.perf_counter() - tick
                    while sim.remaining:
                        t = time.perf_counter()
                        sim.advance()
                        elapsed = time.perf_counter() - t
                        j = sim.pieces - sim.remaining
                        snap = None
                        if (dense and j * hours % 24 == 0) or (
                            block == "l" and j % 2 == 0
                        ):
                            t = time.perf_counter()
                            x = sim.snapshot()
                            snap = time.perf_counter() - t
                            if dense:
                                observe(j, x)
                        latency.append([i, p, h, j, elapsed, snap])
                    end = sim.snapshot()
                    if i == 2 and block == "l":
                        for _ in range(100):
                            t = time.perf_counter()
                            repeated = sim.snapshot()
                            burst.append(time.perf_counter() - t)
                        np.testing.assert_array_equal(repeated, end)
                    row = dict(
                        prep=prep,
                        health=ev.rows,
                        samples=ev.samples,
                        energy=ev.energy.tolist(),
                        exchange=(r.s.rho_cp * r.grid.accumulated).tolist()
                        if audit and not r.control
                        else [],
                        solves=thermal.count - n0,
                        thermal_s=thermal.seconds - t0,
                        linear_s=thermal.linear - l0,
                        advection_s=sim.advection,
                        steps=sim.steps,
                        cfl=sim.cfl,
                        dt=sim.dt,
                    )
                integration = time.perf_counter() - tick
                current[p, h] = end
                tick = time.perf_counter()
                if block != "b" or scientific:
                    out = root / key
                    out.parent.mkdir(parents=True, exist_ok=True)
                    np.save(str(out) + ".npy", end, allow_pickle=False)

                output = time.perf_counter() - tick
                records[key] = dict(
                    row,
                    state=fingerprint(end),
                    initial=fingerprint(initial),
                    donors=[] if r.control else [fingerprint(cb), fingerprint(ca)],
                    obs=obs,
                    integration=integration,
                    output=output,
                )
        memory.append(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        print(tag, i, time.perf_counter() - start, flush=True)
    admission.verify()
    for k, v in pins.items():
        if k.endswith(".nc"):
            assert digest(ROOT / k) == v
    for r, ev in runners.values():
        if not r.control:
            r.grid.kernel.check()
    save(
        root / "result.json",
        dict(
            wall=time.perf_counter() - start,
            cpu=time.process_time() - cpu,
            setup=setup,
            rss=memory,
            records=records,
            latency=latency,
            burst=burst,
            factor_s=sum(ev.setup for r, ev in runners.values()),
        ),
    )


if __name__ == "__main__":
    run(sys.argv[1])
