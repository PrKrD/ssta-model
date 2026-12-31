"""Fresh E05 real-grid matched paired integration and relocation."""

import resource
import shutil
import tempfile
from pathlib import Path
from time import perf_counter as clock

import numpy as np
from e05_work import D, mark, measure, sha

from ssta_model.archive import Collection
from ssta_model.execution import Annual


def size(path):
    files = [p for p in path.rglob("*") if p.is_file()]
    return dict(
        count=len(files),
        logical=sum(p.stat().st_size for p in files),
        allocated=sum(p.stat().st_blocks * 512 for p in files),
        files={str(p.relative_to(path)): p.stat().st_size for p in files},
    )


def trial(profile):
    dest = Path(tempfile.mkdtemp(dir=D, prefix=profile + "-"))
    t = clock()
    run = Annual(dest / "run", qualification=True)
    init = clock() - t
    t = clock()
    if profile == "bare":
        rows = [run.month() for _ in range(12)]
        run.check()
        return dict(
            seconds=clock() - t,
            init=init,
            path=str(dest),
            rss=resource.getrusage(0).ru_maxrss,
            budgets=[{k: v["budget"] for k, v in row.items()} for row in rows],
        )
    out = Collection.create(dest / "archive", run, profile=profile)
    setup = clock() - t
    t = clock()
    pin = out.append(run, 12)
    elapsed = clock() - t
    t = clock()
    view = Collection(dest / "archive", pin)
    verify = clock() - t
    r = dict(
        path=str(dest),
        init=init,
        setup=setup,
        seconds=elapsed,
        verify=verify,
        pin=pin,
        size=size(out.path),
        rss=resource.getrusage(0).ru_maxrss,
    )
    t = clock()
    for h in ("north", "south"):
        with view.open(h) as ds:
            np.testing.assert_array_equal(
                ds.time.values,
                (np.datetime64("2008-03") + np.arange(12)).astype("datetime64[ns]"),
            )
            for phase, case in [("B0", "L0"), ("control", "L_control")]:
                a = ds[phase].values
                for i, month in enumerate(view.summary()):
                    x = np.load(D.parent / "e04g6a/lS" / case / h / (month + ".npy"))
                    y = x if profile == "reference" else np.rint(x / 0.0001) * 0.0001
                    np.testing.assert_array_equal(y, a[i])
    r["compare"] = clock() - t
    from e05_work import read

    for row, ref in zip(
        view.summary().values(),
        read(D / "live-bare.json")["result"]["budgets"],
        strict=True,
    ):
        assert {k: v["budget"] for k, v in row.items()} == ref
    return r


def restart():
    dest = Path(tempfile.mkdtemp(dir=D, prefix="restart-"))
    a = Annual(dest / "run", qualification=True)
    a.month()
    t = clock()
    path, pin = a.checkpoint("state.npz")
    write = clock() - t
    shutil.copytree(path.parent, dest / "moved")
    moved = dest / "moved/state.npz"
    t = clock()
    with np.load(moved) as f:
        for k, x in a._states.items():
            assert x.tobytes() == f[k].tobytes()
    load = clock() - t
    t = clock()
    b = Annual(dest / "resume", qualification=True, restart=(moved, pin))
    resume = clock() - t
    aa = a.month()
    bb = b.month()
    for k, x in a._states.items():
        assert (
            x.tobytes() == b._states[k].tobytes() and aa[k]["budget"] == bb[k]["budget"]
        )
    return dict(
        path=str(dest),
        sha=pin,
        write=write,
        load=load,
        resume=resume,
        size=path.stat().st_size,
        exact=4,
    )


if __name__ == "__main__":
    keys = {str(p): sha(p) for p in Path("src/ssta_model").rglob("*.py")}
    for profile in ("restart", "bare", "routine", "reference"):
        print(profile, flush=True)
        measure(
            "integration",
            "live-" + profile,
            restart if profile == "restart" else lambda: trial(profile),
            keys,
            __file__,
        )
    mark("integration", "verified")
