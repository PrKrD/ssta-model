"""Isolated daily CN compositions; no production method registration."""

import resource
import sys
import time
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np
from e04g5b import (
    CACHE,
    HEMS,
    PHASES,
    REF,
    ROOT,
    Experiment,
    GuardedHistory,
    Screen,
    admit,
    digest,
    endpoint,
    experimental_advance,
    read,
    rep,
    save,
)

from ssta_model.core.higher_order_coupling import schedule

D = ROOT / "runs/e04g5c"
OLD = ROOT / "runs/e04g5b"
WINDOWS = dict(
    w=(1, 2), a=(1, 2), b=(1, 2), n=(11, 12), s=(7, 8), y=(1, 12), r=(12, 12)
)
POLICIES = {
    "H": (12, 0.50),
    "R": (12, 0.25),
    "F": (6, 0.125),
    "D": (24, 0.50),
    "BAB": (24, 0.50),
    "Q4": (24, 0.50),
    "Q6": (24, 0.50),
}


def compose(name, order, delta, offset):
    if order != "ABA" or delta != 86400 or name not in ("BAB", "Q4", "Q6"):
        raise ValueError("Not a daily CN trial")
    if name == "BAB":
        return schedule("BAB", delta, offset)
    edge = int(name[1]) * 3600
    return [
        ("A", edge, offset),
        ("B", delta / 2, offset),
        ("A", delta - 2 * edge, offset + edge),
        ("B", delta / 2, offset + delta / 2),
        ("A", edge, offset + delta - edge),
    ]


def check(folder, rate, target):
    for row in read(folder / "advection.json"):
        dt = row["coupling_dt_seconds"]
        n = int(np.ceil(dt / (target / rate)))
        if (
            row["experimental_target"] != target
            or row["substeps"] != n
            or not np.isclose(
                row["max_absolute_face_CFL"], rate * dt / n, rtol=0, atol=1e-14
            )
        ):
            raise ValueError("Wrong RK schedule")


def run(tag):
    if not __debug__ or tag[:1] not in WINDOWS or tag[1:] not in POLICIES:
        raise ValueError("Unknown screen")
    name = tag[1:]
    hours, target = POLICIES[name]
    first, last = WINDOWS[tag[0]]
    root = D / tag
    root.mkdir()
    start = time.perf_counter()
    admission, rs, f = admit(CACHE)
    history = GuardedHistory(root, admission, rs, f, annual=True)
    exp = Experiment("D")
    identity = exp.identity()
    for file in ("e04g5a.py", "e04g5b.py", "e04g5c.py"):
        identity["artifacts"][file] = digest(Path(__file__).with_name(file))
    trial = dict(
        identity=identity,
        inputs=history.identity,
        method=name,
        hours=hours,
        target=target,
        experimental=True,
    )
    save(root / "trial.json", dict(trial, first=first, last=last))
    prior = D / ("y" + name)
    if tag.startswith("r") and read(prior / "trial.json") != dict(
        trial, first=1, last=12
    ):
        raise ValueError("Different restart")
    cases = {}
    runners = {}
    states = {}
    pins = {}
    current = {}
    for h in HEMS:
        for p in PHASES:
            base = rs[p, h]
            case = replace(base.case, days=hours / 24)
            r = Screen(
                ROOT,
                {},
                base.item,
                h,
                control=base.control,
                days=case.days,
                configuration_path=rep.b.CONFIG,
                forcing_provider=base.forcing_provider,
                months=rep.b.MONTHS,
                prescribed_source_provider=base.prescribed_source_provider,
                b_case=case,
                sites=rep.sites(base.data, h),
            )
            key = p + "/" + h
            cases[key] = r.effective_case()
            assert cases[key] == dict(history.identity["cases"][key], days=case.days)
            if not r.control:
                r.grid.advance = partial(experimental_advance, r.grid, target)
            ev = exp.trial(r)
            ev.experimental_cfl = target
            ev.primary_clock = True
            if name in ("BAB", "Q4", "Q6"):
                ev.experimental_split = name
                ev.experimental_schedule = partial(compose, name)
            runners[p, h] = r, ev
            path = Path(key) / str(r.months[first - 1]) / "states.nc"
            file = REF / path if first > 1 else REF / f"initial_{h}.nc"
            if tag.startswith("r"):
                file = prior / "output" / path
                assert (
                    digest(file)
                    == read(prior / "result.json")["states"][str(Path("output") / path)]
                )
            pins[str(file.relative_to(ROOT))] = digest(file)
            current[p, h] = endpoint(file)
    setup = time.perf_counter() - start
    audit = 0.0
    for i in range(first, last + 1):
        for h in HEMS:
            before = current["L_control", h]
            for p in PHASES:
                r, ev = runners[p, h]
                ev.sample_completed = i in (1, 2, 7, 8, 11, 12)
                r.s.check_operator()
                folder = root / "output" / p / h / str(r.months[i])
                initial = current[p, h]
                cb, ca = (
                    (None, None) if r.control else (before, current["L_control", h])
                )
                meta = history.provenance(p, h)
                meta.update(
                    resolved_case=cases[p + "/" + h],
                    experimental_precision=identity["precision"],
                    experimental_split=getattr(ev, "experimental_split", None),
                    experimental_cfl=target,
                    clock_hours=hours,
                )
                current[p, h] = r.month(
                    i,
                    initial,
                    cb,
                    ca,
                    folder,
                    provenance=meta,
                    completed_states=ev.sample_completed and not r.control,
                    evaluation=ev,
                )
                t = time.perf_counter()
                file = folder / "states.nc"
                np.testing.assert_array_equal(endpoint(file), current[p, h])
                states[str(file.relative_to(root))] = digest(file)
                review = rep.verify(
                    folder,
                    r,
                    i,
                    initial,
                    cb,
                    ca,
                    dict(history.identity, cases=cases),
                    evaluation=ev,
                )
                if not r.control:
                    check(folder, float(r.grid.absolute_rate.max()), target)
                assert not ev.breaches
                save(folder / "evaluation.json", dict(audit=review, accepted=False))
                audit += time.perf_counter() - t
        print(tag, i, time.perf_counter() - start, flush=True)
    admission.verify()
    for file, value in pins.items():
        assert digest(ROOT / file) == value
    for r, ev in runners.values():
        if not r.control:
            r.grid.kernel.check()
    save(
        root / "result.json",
        dict(
            wall=time.perf_counter() - start,
            setup=setup,
            audit=audit,
            rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            states=states,
            reference=pins,
            storage={p + "/" + h: ev.storage() for (p, h), (_, ev) in runners.items()},
        ),
    )


if __name__ == "__main__":
    run(sys.argv[1])
