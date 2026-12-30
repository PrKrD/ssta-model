"""Single-process matched execution and persistent D50 latency trials."""

import hashlib
import resource
import sys
import time
from dataclasses import replace
from functools import partial
from pathlib import Path
from unittest.mock import patch

import e04g5d as old
import numpy as np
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

from ssta_model.services import Interactive, Service, configure, scientific_month

D = ROOT / "runs/e04g6a"


class Verification(Decade):
    def month(self, *args, **kwargs):
        if not hasattr(self, "service"):
            configure(self, Service.VERIFICATION)
        kwargs["provenance"]["service"] = self.service.value
        return super().month(*args, **kwargs)


def fingerprint(x):
    return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()


def run(tag):
    block, name = tag
    if not __debug__ or block not in "wablrp" or name not in "BVSI":
        raise ValueError("Invalid trial")
    root = D / tag
    root.mkdir()
    if name in "BV":
        with (
            patch.object(old, "D", root),
            patch.object(old, "Decade", Verification if name == "V" else Decade),
        ):
            old.run(("w" if block in "wp" else "a") + "D50")
        return
    service = Service.SCIENTIFIC if name == "S" else Service.INTERACTIVE
    first, last = {
        "w": (1, 2),
        "a": (1, 12),
        "b": (1, 12),
        "l": (1, 60),
        "r": (13, 13),
        "p": (1, 2),
    }[block]
    hours, target = 12, 0.5
    start = time.perf_counter()
    cpu = time.process_time()
    admission, rs, f = admit(CACHE)
    history = GuardedHistory(root, admission, rs, f, annual=True)
    forcing = {h: extend(h, rs["L0", h].forcing_provider) for h in HEMS}
    exp = Experiment("D")
    identity = exp.identity()
    for file in ("e04g5a.py", "e04g5b.py", "e04g5c.py", "e04g5d.py", "e04g6a.py"):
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
            if not r.control:
                r.grid.advance = partial(experimental_advance, r.grid, target)
            ev = exp.trial(r)
            ev.experimental_cfl = target
            ev.primary_clock = True

            runners[p, h] = r, ev
            path = REF / f"initial_{h}.nc"
            pins[str(path.relative_to(ROOT))] = digest(path)
            current[p, h] = endpoint(path)
    trial = dict(
        inputs=history.identity,
        cases=cases,
        identity=identity,
        service=service.value,
        method="D50",
        hours=hours,
        target=target,
        initial=pins,
    )
    save(root / "trial.json", trial)
    if first > 1:
        prior = D / "lS"
        if read(prior / "trial.json") != trial:
            raise ValueError("Changed restart identity")
        for p, h in runners:
            key = f"{p}/{h}/{MONTHS[first - 1]}"
            current[p, h] = np.load(prior / (key + ".npy"), allow_pickle=False)
            if (
                fingerprint(current[p, h])
                != read(prior / "result.json")["records"][key]["state"]
            ):
                raise ValueError("Restart digest mismatch")
    sessions = (
        {k: Interactive(r, ev, current[k]) for k, (r, ev) in runners.items()}
        if name == "I"
        else {}
    )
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
                key = f"{p}/{h}/{MONTHS[i]}"
                dense = i == 1 and not r.control
                obs = {}

                def observe(j, x):
                    obs[str(j)] = fingerprint(x)

                tick = time.perf_counter()
                if name == "S":
                    end, row = scientific_month(
                        r, ev, i, initial, cb, ca, observe=observe if dense else None
                    )
                else:
                    sim = sessions[p, h]
                    thermal = sim.thermal
                    t0, l0, n0 = thermal.seconds, thermal.linear, thermal.count
                    sim.begin(i, cb, ca)
                    while sim.remaining:
                        t = time.perf_counter()
                        sim.advance()
                        elapsed = time.perf_counter() - t
                        j = sim.pieces - sim.remaining
                        snap = None
                        if dense or (block == "l" and j % 2 == 0):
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
                if name == "S":
                    out = root / key
                    out.parent.mkdir(parents=True, exist_ok=True)
                    np.save(str(out) + ".npy", end, allow_pickle=False)
                    save(out.with_suffix(".json"), row)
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
