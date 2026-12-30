"""Isolated D trials. Tags encode period, maximum hours and CFL thousandths."""

import resource
import sys
import time
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np
from e04g5a import (
    CACHE,
    HEMS,
    PHASES,
    REF,
    ROOT,
    Experiment,
    GuardedHistory,
    Screen,
    Solver,
    admit,
    clock,
    digest,
    endpoint,
    read,
    rep,
    save,
)
from e04g5b_controls import TARGETS, D

WINDOWS = dict(
    w=(1, 2), a=(1, 2), b=(1, 2), f=(1, 2), s=(7, 8), n=(11, 12), y=(1, 12), r=(12, 12)
)


def decode(tag):
    if not __debug__ or len(tag) != 6 or tag[0] not in WINDOWS or not tag[1:].isdigit():
        raise ValueError("Invalid trial")
    hours, target = int(tag[1:3]), int(tag[3:]) / 1000
    if hours not in (6, 12, 18, 24) or target not in TARGETS:
        raise ValueError("Unscreened policy")
    return tag[0], hours, target


def experimental_advance(grid, target, t, duration, boundary, method, *, cfl):
    # Only the experimental instance receives this schedule. Production
    # continues to reject anything above .25 in TransportGrid.advance.
    if (
        method != "muscl"
        or cfl != 0.25
        or target not in TARGETS
        or not np.isfinite(duration)
        or duration <= 0
    ):
        raise ValueError("Unadmitted experimental transport")
    rate = float(grid.absolute_rate.max())
    n = max(1, int(np.ceil(duration / (target / rate)))) if rate else 1
    state, info = grid._advance_steps(t, duration, boundary, method, 0.0, n)
    achieved = info["max_absolute_face_CFL"]
    if not 0 <= achieved <= target + 1e-12:
        raise ValueError("Experimental CFL")
    info.update(experimental_target=target, exceeds_reference=achieved > 0.25)
    return state, info


def check_schedule(folder, plan):
    rows = read(folder / "advection.json")
    if len(rows) != plan["half"] or any(
        x["substeps"] != plan["sub"]
        or not np.isclose(x["max_absolute_face_CFL"], plan["cfl"], rtol=0, atol=1e-14)
        for x in rows
    ):
        raise ValueError("Schedule mismatch")
    if read(folder / "performance.json")["advection_substeps"] != plan["steps"]:
        raise ValueError("Incorrect work")


def run(tag):
    mode, hours, target = decode(tag)
    first, last = WINDOWS[mode]
    fixed = mode == "f"
    root = D / tag
    root.mkdir()
    start = time.perf_counter()
    cpu = time.process_time()
    a, rs, f = admit(CACHE)
    history = GuardedHistory(root, a, rs, f, annual=True)
    exp = Experiment("D")
    identity = exp.identity()
    for file in ("e04g5a.py", "e04g5b.py", "e04g5b_controls.py"):
        identity["artifacts"][file] = digest(Path(__file__).with_name(file))
    identity["controls"] = digest(D / "controls.json")
    restart = None
    if mode == "r":
        restart = D / ("y" + tag[1:])
        original = read(restart / "trial.json")
        if (
            any(original[k] != v for k, v in identity.items())
            or original["inputs"] != history.identity
            or (
                original["hours"],
                original["target"],
                original["first"],
                original["last"],
                original["fixed"],
            )
            != (hours, target, 1, 12, False)
        ):
            raise ValueError("Incompatible continuation")
        saved = read(restart / "result.json")["states"]
    cases = {}
    runners = {}
    trials = {}
    pins = {}

    def path(p, h, i):
        return (
            REF / p / h / str(rep.b.MONTHS[i]) / "states.nc"
            if i
            else REF / f"initial_{h}.nc"
        )

    def reference(p, h, i):
        file = path(p, h, i)
        pins[str(file.relative_to(REF))] = digest(file)
        return endpoint(file)

    previous = {}
    for h in HEMS:
        for p in PHASES:
            if restart:
                key = f"output/{p}/{h}/{rep.b.MONTHS[first - 1]}/states.nc"
                if digest(restart / key) != saved[key]:
                    raise ValueError("Changed restart state")
                previous[p, h] = endpoint(restart / key)
            else:
                previous[p, h] = reference(p, h, first - 1)
            if fixed and p == "L_control":
                continue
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
            if cases[key] != dict(history.identity["cases"][key], days=case.days):
                raise ValueError("Non-clock change")
            if not r.control:
                r.grid.advance = partial(experimental_advance, r.grid, target)
            runners[p, h] = r
            trials[p, h] = {}
    audit_inputs = dict(history.identity, cases=cases)
    save(
        root / "trial.json",
        dict(
            **identity,
            inputs=history.identity,
            experimental_cases=cases,
            first=first,
            last=last,
            target=target,
            original_limit=0.25,
            continuation=restart.name if restart else None,
            hours=hours,
            fixed=fixed,
            experimental=True,
        ),
    )
    setup = time.perf_counter() - start
    audits = 0.0
    states = {}
    for i in range(first, last + 1):
        for h in HEMS:
            before = previous["L_control", h]
            for p in PHASES:
                if fixed and p == "L_control":
                    previous[p, h] = reference(p, h, i)
                    continue
                r = runners[p, h]
                dt = clock(r.months[i], hours, 0)["dt"]
                cache = trials[p, h]
                if dt not in cache:
                    cache[dt] = Solver(r, "direct") if cache else exp.trial(r)
                ev = cache[dt]
                ev.primary_clock = True
                ev.experimental_cfl = target
                ev.sample_completed = i in (1, 2, 7, 8, 11, 12)
                r.s.check_operator()
                folder = root / "output" / p / h / str(r.months[i])
                initial = previous[p, h]
                cb, ca = (
                    (None, None) if r.control else (before, previous["L_control", h])
                )
                provenance = history.provenance(p, h)
                provenance.update(
                    resolved_case=cases[p + "/" + h],
                    experimental_precision=identity["precision"],
                    clock_hours=hours,
                    experimental_cfl=target,
                    historical_cfl=0.25,
                    fixed_E04f_bracket=fixed,
                )
                result = r.month(
                    i,
                    initial,
                    cb,
                    ca,
                    folder,
                    provenance=provenance,
                    completed_states=ev.sample_completed and not r.control,
                    evaluation=ev,
                )
                t = time.perf_counter()
                file = folder / "states.nc"
                np.testing.assert_array_equal(result, endpoint(file))
                states[str(file.relative_to(root))] = digest(file)
                audit = rep.verify(
                    folder, r, i, initial, cb, ca, audit_inputs, evaluation=ev
                )
                expected = clock(
                    r.months[i],
                    hours,
                    float(r.grid.absolute_rate.max()) if not r.control else 0.0,
                    target,
                )
                check_schedule(folder, expected)
                save(
                    folder / "evaluation.json",
                    dict(
                        audit=audit,
                        breaches=ev.breaches,
                        accepted=False,
                        schedule=expected,
                        exceeds=expected["cfl"] > 0.25,
                    ),
                )
                audits += time.perf_counter() - t
                previous[p, h] = result
        print(tag, i, time.perf_counter() - start, flush=True)
    a.verify()
    for file, value in pins.items():
        assert digest(REF / file) == value
    for r in runners.values():
        if not r.control:
            r.grid.kernel.check()
    save(
        root / "result.json",
        dict(
            wall=time.perf_counter() - start,
            cpu=time.process_time() - cpu,
            setup=setup,
            audit=audits,
            rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            states=states,
            reference=pins,
            storage={
                p + "/" + h: [v.storage() for v in group.values()]
                for (p, h), group in trials.items()
            },
        ),
    )


if __name__ == "__main__":
    run(sys.argv[1])
