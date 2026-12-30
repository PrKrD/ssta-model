"""Bounded calendar screen. Experimental float64 output, never a production history."""

import resource
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
from e04g3_bench import REF, ROOT, admit, digest, endpoint, read, save
from e04g3_bench import representative as rep
from e04g4d import CACHE, Experiment, Solver

from ssta_model.headless import GuardedHistory
from ssta_model.monthly import MonthlyRunner

D = ROOT / "runs/e04g5a"
HOURS = (3, 6, 12, 18, 24, 36, 48, 72)
PHASES = ("L_control", "L0")
HEMS = ("north", "south")


def clock(month, hours, rate, target=0.25):
    seconds = int(
        ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
        / np.timedelta64(1, "s")
    )
    n = int(np.ceil(seconds / (hours * 3600)))
    dt = seconds / n
    sub = max(1, int(np.ceil(dt / 2 / (target / rate)))) if rate else 0
    return dict(
        month=str(month),
        seconds=seconds,
        dt=dt,
        n=n,
        half=2 * n if rate else 0,
        sub=sub,
        steps=2 * n * sub,
        rhs=4 * n * sub,
        monitors=n * (3 if rate else 1),
        solves=n,
        records=n,
        cfl=rate * dt / (2 * sub) if sub else 0,
    )


def forecast(rs):
    result = {}
    for h in HEMS:
        for p in PHASES:
            rate = float(rs[p, h].grid.absolute_rate.max()) if p == "L0" else 0.0
            ref = ROOT / "runs/e04g4d/yD/output" / p / h
            perf = [read(f / "performance.json") for f in sorted(ref.iterdir())]
            solves = [s for f in sorted(ref.iterdir()) for s in read(f / "solves.json")]
            setup = sum(s["matrix_setup_seconds"] for s in solves)
            adv = sum(x["advection_seconds"] for x in perf)
            other = sum(x["integration_seconds"] for x in perf) - adv - setup
            for hours in HOURS:
                rows = [clock(m, hours, rate) for m in rs[p, h].months[1:13]]
                seen = set()
                for x in rows:
                    x["new"] = x["dt"] not in seen
                    seen.add(x["dt"])
                    x["prediction"] = (
                        setup * x["new"]
                        + other * x["n"] / len(solves)
                        + (
                            adv
                            * x["steps"]
                            / sum(y["advection_substeps"] for y in perf)
                            if rate
                            else 0
                        )
                    )
                result[f"{p}/{h}/{hours}"] = rows
    return result


class Screen(MonthlyRunner):
    def _resolved(self, phase, backend):
        if self.configuration_path != rep.b.CONFIG or not np.array_equal(
            self.months, rep.b.MONTHS
        ):
            raise ValueError("Changed calendar")
        return replace(
            rep.b.resolve(self.root, phase, self.h, 0.5, backend), days=self.days
        )


def run(tag):
    if (
        not __debug__
        or not tag.isalnum()
        or tag[0] not in "wabrfs"
        or int(tag[1:]) not in HOURS[1:]
    ):
        raise ValueError("Invalid trial")
    hours = int(tag[1:])
    fixed = tag.startswith("f")
    first = 7 if tag.startswith("s") else 1
    root = D / tag
    root.mkdir()
    start = time.perf_counter()
    cpu = time.process_time()
    a, rs, f = admit(CACHE)
    history = GuardedHistory(root, a, rs, f, annual=True)
    exp = Experiment("D")
    identity = exp.identity()
    identity["artifacts"]["e04g5a.py"] = digest(Path(__file__))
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
            hours=hours,
            fixed=fixed,
            experimental=True,
        ),
    )
    setup = time.perf_counter() - start
    audits = 0.0
    states = {}
    for i in [first, first + 1]:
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
                    fixed_E04f_bracket=fixed,
                )
                result = r.month(
                    i,
                    initial,
                    cb,
                    ca,
                    folder,
                    provenance=provenance,
                    completed_states=i == 1 and not r.control,
                    evaluation=ev,
                )
                t = time.perf_counter()
                file = folder / "states.nc"
                np.testing.assert_array_equal(result, endpoint(file))
                states[str(file.relative_to(root))] = digest(file)
                audit = rep.verify(
                    folder, r, i, initial, cb, ca, audit_inputs, evaluation=ev
                )
                save(
                    folder / "evaluation.json",
                    dict(audit=audit, breaches=ev.breaches, accepted=False),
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
    if sys.argv[1] == "forecast":
        save(D / "forecast.json", forecast(admit(CACHE)[1]))
    else:
        run(sys.argv[1])
