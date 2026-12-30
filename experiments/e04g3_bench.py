"""Isolated E04g-3 evaluation: no journal, no acceptance or production resume."""

import json
from pathlib import Path

import numpy as np

from ssta_model import prospective, representative
from ssta_model.monthly_audit import endpoint

ROOT = Path.cwd()
D = ROOT / "runs/e04g3"
REF = ROOT / "runs/e04f/native-annual/output"


def read(p):
    return json.loads(p.read_bytes())


def admit(old=ROOT / "runs/e04g2"):
    a = prospective.admit(
        ROOT,
        "native",
        qualification=True,
        cache=old / "cache",
        expected=read(old / "pin.json"),
    )
    rs, f = representative.real_runners(a, annual=True)
    return a, rs, f


class Captured(Exception):
    pass


def sample(r, i, *, directory=D):
    phase = "L_control" if r.control else "L0"

    def state(p, j):
        return endpoint(
            REF / p / r.h / str(r.months[j]) / "states.nc"
            if j
            else REF / f"initial_{r.h}.nc"
        )

    from unittest.mock import patch

    from ssta_model.core import diffusion

    args = []
    step = r.s.step

    def stage(T, q, dt):
        g = r.s.geometry
        args.extend(
            [
                g.reduce(T, r.s.native_mass) / g.mass,
                g.reduce(q, r.s.native_area) / r.s.rho_cp,
                dt,
            ]
        )
        return step(T, q, dt)

    def capture(A, b, **kw):
        args.extend([A, b, kw["x0"], kw["M"]])
        raise Captured

    # Capture the actual B stage after the first transport half-step.
    import tempfile

    with (
        tempfile.TemporaryDirectory(dir=directory) as tmp,
        patch.object(diffusion, "cg", capture),
        patch.object(r.s, "step", stage),
    ):
        try:
            r.month(
                i,
                state(phase, i - 1),
                *(
                    (None, None)
                    if r.control
                    else (state("L_control", i - 1), state("L_control", i))
                ),
                Path(tmp) / "month",
            )
        except Captured:
            pass
    return args


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, allow_nan=False)


def digest(path):
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(name, tag, months, prior=None, *, experiment=None):
    import os
    import resource
    import time

    from e04g3_solver import Trial

    from ssta_model.headless import GuardedHistory

    if not __debug__ or not tag.isalnum() or not 1 <= months <= 12:
        raise ValueError("Invalid trial")
    directory = D if experiment is None else experiment.directory
    root = directory / tag
    root.mkdir()
    start = time.perf_counter()
    cpu = time.process_time()
    a, rs, f = admit() if experiment is None else admit(experiment.cache)
    history = GuardedHistory(root, a, rs, f, annual=True)
    lib = D / "lines.so"
    identity = dict(
        policy=name,
        inputs=history.identity,
        experimental=True,
        artifacts={
            p.name: digest(p)
            for p in (
                []
                if experiment is not None
                else [
                    lib,
                    Path(__file__),
                    Path(__file__).with_name("e04g3_solver.py"),
                    Path(__file__).with_name("e04g3_lines.c"),
                ]
            )
        },
    )
    if experiment is None:
        ev = {k: Trial(r, name, lib) for k, r in rs.items()}
    else:
        identity.update(experiment.identity())
        ev = {k: experiment.trial(r) for k, r in rs.items()}
    save(root / "trial.json", identity)
    out = root / "output"
    previous = {}
    starts = 1
    if prior:
        if (
            not prior.isalnum()
            or months != 2
            or read(directory / prior / "trial.json") != identity
        ):
            raise ValueError("Not a matched experiment")
        starts = 2
    for h in ("north", "south"):
        for phase in ("L_control", "L0"):
            if prior:
                path = directory / prior / "output" / phase / h / "2008-02/states.nc"
                if (
                    digest(path)
                    != read(directory / prior / "result.json")["states"][
                        str(path.relative_to(directory / prior))
                    ]
                ):
                    raise ValueError("Changed restart")
            else:
                path = REF / f"initial_{h}.nc"
            previous[phase, h] = endpoint(path)
    setup = time.perf_counter() - start
    states = {}
    for i in range(starts, months + 1):
        for h in ("north", "south"):
            before = previous["L_control", h]
            for phase in ["L_control", "L0", "fine"] if i == 1 else ["L_control", "L0"]:
                r = rs[phase, h]
                trial = ev[phase, h]
                trial.breaches.clear()
                r.s.check_operator()
                fine = phase == "fine"
                folder = out / phase / h / str(r.months[i])
                initial = before if fine else previous[phase, h]
                cb, ca = (
                    (None, None) if r.control else (before, previous["L_control", h])
                )
                provenance = history.provenance("refinement" if fine else phase, h)
                provenance["experimental_solver"] = name
                if experiment is not None:
                    provenance["experimental_precision"] = identity["precision"]
                result = r.month(
                    i,
                    initial,
                    cb,
                    ca,
                    folder,
                    provenance=provenance,
                    completed_states=i == 1 and not r.control,
                    evaluation=trial,
                )
                path = folder / "states.nc"
                np.testing.assert_array_equal(result, endpoint(path))
                states[str(path.relative_to(root))] = digest(path)
                audit = representative.verify(
                    folder, r, i, initial, cb, ca, history.identity, evaluation=trial
                )
                save(
                    folder / "evaluation.json",
                    dict(audit=audit, breaches=trial.breaches, accepted=False),
                )
                if fine:
                    detail, physical = representative.refinement_reports(
                        r, out / "L0" / h / str(r.months[i]), folder
                    )
                    save(folder / "refinement.json", [detail, physical])
                else:
                    previous[phase, h] = result
        print(tag, i, time.perf_counter() - start, flush=True)
    a.verify()
    save(
        root / "result.json",
        dict(
            wall=time.perf_counter() - start,
            setup=setup,
            cpu=time.process_time() - cpu,
            rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            load=os.getloadavg(),
            states=states,
            restart=prior,
        ),
    )


if __name__ == "__main__":
    import sys

    run(sys.argv[1], sys.argv[2], int(sys.argv[3]), *sys.argv[4:])
