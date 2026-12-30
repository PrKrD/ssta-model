"""Continuous paired historical qualification; no production method registration."""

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
from e04g5c import check, compose

from ssta_model.data.annual24 import PAIRS, AnnualForcing, load_pair
from ssta_model.data.scientific import verified_products

D = ROOT / "runs/e04g5d"
MONTHS = np.datetime64("2008-01", "M") + np.arange(121)
CLOCK = "120 completed monthly endpoints; 2008-02 through 2018-01"
WINDOWS = dict(
    w=(1, 2), a=(1, 12), b=(1, 12), l=(13, 120), r=(61, 62), u=(115, 116), v=(119, 120)
)
POLICIES = {
    "R": (12, 0.25),
    "D25": (12, 0.25),
    "D50": (12, 0.5),
    "Q6": (24, 0.5),
    "D24": (24, 0.5),
    "F": (6, 0.125),
}


def extend(h, original):
    pcs, t, e = load_pair(ROOT, h, list(verified_products(ROOT, h))[2], MONTHS)
    np.testing.assert_array_equal(pcs[:61], original.pcs)
    np.testing.assert_array_equal(t, original.turbulent)
    np.testing.assert_array_equal(e, original.ekman)
    pcs.flags.writeable = False
    return AnnualForcing(
        pcs,
        t,
        e,
        dict(original.identity, historical_months=MONTHS.astype(str).tolist()),
    )


class Zero(rep.ZeroIncoming):
    def __call__(self, index):
        if index not in range(1, len(MONTHS)):
            raise ValueError("Outside decade")
        return {rep.SOURCE_NAME: np.where(self.active, 0.0, np.nan)}


class Decade(Screen):
    def _resolved(self, phase, backend):
        if self.configuration_path != rep.b.CONFIG or not np.array_equal(
            self.months, MONTHS
        ):
            raise ValueError("Changed calendar")
        return replace(
            rep.b.resolve(self.root, phase, self.h, 0.5, backend),
            days=self.days,
            clock=CLOCK,
        )

    def _check_forcing(self):
        f = self.forcing_provider
        if (
            (f.identity.get("basis_sha256"), f.identity.get("runtime_sha256"))
            != PAIRS[self.h]
            or f.identity.get("historical_months") != self.months.astype(str).tolist()
            or f.pcs.shape != (len(MONTHS), 24)
            or not np.isfinite(f.pcs).all()
            or any(
                v.shape != (24, *self.data["active"].shape)
                or not np.array_equal(np.isfinite(v[0]), self.data["active"])
                for v in (f.turbulent, f.ekman)
            )
        ):
            raise ValueError("Wrong forcing")


def run(tag):
    if not __debug__ or tag[:1] not in WINDOWS or tag[1:] not in POLICIES:
        raise ValueError("Unknown screen")
    name = tag[1:]
    hours, target = POLICIES[name]
    first, last = WINDOWS[tag[0]]
    root = D / tag
    root.mkdir()
    cpu = time.process_time()
    start = time.perf_counter()
    admission, rs, f = admit(CACHE)
    history = GuardedHistory(root, admission, rs, f, annual=True)
    forcing = {h: extend(h, rs["L0", h].forcing_provider) for h in HEMS}
    exp = Experiment("R" if name == "R" else "D")
    identity = exp.identity()
    for file in ("e04g5a.py", "e04g5b.py", "e04g5c.py", "e04g5d.py"):
        identity["artifacts"][file] = digest(Path(__file__).with_name(file))
    trial = dict(
        identity=identity,
        inputs=history.identity,
        calendar=MONTHS.astype(str).tolist(),
        method=name,
        hours=hours,
        target=target,
        experimental=True,
    )
    save(root / "trial.json", dict(trial, first=first, last=last))
    if first > 1:
        prior = D / (
            "a" + name if first == 13 else "lR" if tag[0] in "uv" else "l" + name
        )
        source = read(prior / "trial.json")
        if first == 13 or tag[0] == "r":
            if source != dict(
                trial, first=1 if first == 13 else 13, last=12 if first == 13 else 120
            ):
                raise ValueError("Different restart")
        elif (
            source["inputs"] != history.identity
            or source["calendar"] != trial["calendar"]
            or source["method"] != "R"
        ):
            raise ValueError("Different reference")
    cases = {}
    runners = {}
    states = {}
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
            if not r.control:
                r.grid.advance = partial(experimental_advance, r.grid, target)
            ev = exp.trial(r)
            ev.experimental_cfl = target
            ev.primary_clock = True
            if name == "Q6":
                ev.experimental_split = name
                ev.experimental_schedule = partial(compose, name)
            runners[p, h] = r, ev
            path = Path(key) / str(r.months[first - 1]) / "states.nc"
            file = REF / path if first > 1 else REF / f"initial_{h}.nc"
            if first > 1:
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
                ev.sample_completed = i in (1, 115, 116, 119, 120)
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
        if not r.control and exp.transport != "ref":
            r.grid.kernel.check()
    save(
        root / "result.json",
        dict(
            cpu=time.process_time() - cpu,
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
