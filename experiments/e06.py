"""E06 single-process qualification. Run one fresh process per named case."""

import json
import resource
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter as clock

import numpy as np

from ssta_model.archive import Collection
from ssta_model.execution import Model
from ssta_model.file_identity import digest

D = Path("runs/e06")
CASES = {
    "five": ("2008-02", "2013-01", "D", "scientific", "reference"),
    "R": ("2008-02", "2008-02", "R", "verification", None),
    "first": ("1979-01", "1979-01", "auto", "scientific", None),
    "last": ("2026-10", "2026-10", "auto", "scientific", None),
    **{
        k: ("1999-12", "2000-02", *v)
        for k, v in {
            "D": ("auto", "scientific", None),
            "C": ("C", "scientific", None),
            "verify": ("D", "verification", None),
            "interactive": ("D", "interactive", None),
            "routine": ("D", "scientific", "routine"),
            "reference": ("D", "scientific", "reference"),
            "visual": ("D", "interactive", "visual"),
            "resume": ("D", "scientific", "reference"),
        }.items()
    },
}


def read(p):
    return json.loads(Path(p).read_bytes())


def write(p, x):
    tmp = p.with_suffix(".pending")
    tmp.write_text(json.dumps(x, allow_nan=False, indent=2))
    tmp.replace(p)


def mark(stage, status, **kw):
    p = D / "progress.json"
    if p.exists():
        r = read(p)
        r["events"].append(
            dict(
                stage=stage,
                status=status,
                utc=datetime.now(timezone.utc).isoformat(),
                **kw,
            )
        )
        r["stages"][stage] = status
        write(p, r)


def tree():
    return subprocess.check_output(["git", "write-tree"], text=True).strip()


def size(p):
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


def trial(name):
    start, end, backend, service, profile = CASES[name]
    freeze = read(D / "freeze.json")
    if tree() != freeze["tree"] or digest(__file__) != freeze["driver"]:
        raise ValueError("Changed qualification tree")
    key = digest(D / "freeze.json")
    dest = D / name
    result = D / (name + ".json")
    if result.exists():
        assert read(result)["key"] == key
        return
    dest.mkdir(exist_ok=True)
    mark("qualification", "in progress", name=name, key=key)
    t = clock()
    options = dict(
        start=start, end=end, backend=backend, service=service, qualification=True
    )
    stages = (
        [11, 1, 12, 12, 12, 12]
        if name == "five"
        else [1, 2]
        if name == "resume"
        else [len(np.arange(np.datetime64(start), np.datetime64(end) + 1))]
    )
    history = [read(p) for p in sorted(dest.glob("stage-*.json"))]
    if history:
        last = history[-1]
        assert last["key"] == key and last["checkpoint"]
        options["restart"] = last["checkpoint"]
    run = Model(Path(tempfile.mkdtemp(dir=dest)) / "run", **options)
    init = clock() - t
    assert run.time == np.datetime64(start) + run.completed
    t = clock()
    archive = None
    if profile:
        archive = (
            Collection(dest / "fields", history[-1]["tip"])
            if history
            else Collection.create(
                dest / "fields",
                run,
                profile=profile,
                cadence="daily" if name == "routine" else "monthly",
            )
        )
    setup = clock() - t
    for n, count in enumerate(stages[len(history) :], len(history)):
        t = clock()
        rows = {}
        if archive:
            tip = archive.append(run, count)
            rows = archive.summary()
        else:
            tip = None
            for _ in range(count):
                month = run.months[run.completed]
                rows[month] = run.month()
                for k in rows[month]:
                    np.save(
                        dest / (month + "-" + k.replace("/", "-") + ".npy"),
                        run.snapshot(*k.split("/")),
                    )
            run.check()
        elapsed = clock() - t
        checkpoint = None
        t = clock()
        if run.completed < len(run.months):
            path, pin = run.checkpoint(f"after-{run.completed}.npz")
            checkpoint = [str(path), pin]
        checkpoint_s = clock() - t
        item = dict(
            key=key,
            start=list(rows)[0],
            end=list(rows)[-1],
            seconds=elapsed,
            checkpoint=checkpoint,
            checkpoint_s=checkpoint_s,
            tip=tip,
            rows=rows,
        )
        stage = dest / f"stage-{n}.json"
        write(stage, item)
        history.append(item)
        mark(
            "qualification",
            "completed",
            name=name,
            stage_file=str(stage),
            sha=digest(stage),
            through=run.completed,
        )
        print(name, run.completed, elapsed, flush=True)
        if name == "resume" and n == 0:
            t = clock()
            shutil.copytree(run.directory, dest / "moved")
            run = Model(
                dest / "restart", restart=(dest / "moved" / path.name, pin), **options
            )
            archive = Collection(dest / "fields", tip)
            setup += clock() - t
    t = clock()
    if archive:
        archive.verify(require_complete=True)
    run.check()
    verify = clock() - t
    assert run.time == np.datetime64(end) + 1
    write(
        result,
        dict(
            key=key,
            case=CASES[name],
            resolved=run.backend,
            init=init,
            setup=setup,
            seconds=sum(r["seconds"] for r in history),
            verify=verify,
            months=run.completed,
            tip=tip,
            bytes=size(dest),
            archive=size(dest / "fields"),
            rss=resource.getrusage(0).ru_maxrss,
            factors=run.factors,
            files={str(p): digest(p) for p in dest.rglob("*") if p.is_file()},
        ),
    )
    mark(
        "qualification", "completed", name=name, result=str(result), sha=digest(result)
    )


if __name__ == "__main__":
    name = sys.argv[1]
    if name == "freeze":
        assert not (D / "freeze.json").exists()
        write(
            D / "freeze.json",
            dict(
                tree=tree(),
                driver=digest(__file__),
                cases=CASES,
                plan=digest(D / "plan.md"),
                utc=datetime.now(timezone.utc).isoformat(),
            ),
        )
        mark("review", "completed")
        mark("implementation", "completed", freeze=digest(D / "freeze.json"))
    else:
        try:
            trial(name)
        except Exception as e:
            mark(
                "qualification",
                "failed numerically"
                if isinstance(e, AssertionError)
                else "failed operationally",
                name=name,
                reason=repr(e),
            )
            raise
