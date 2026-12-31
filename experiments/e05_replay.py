"""Isolate final writer overhead by replaying exact live callbacks at endpoints."""

import json
import tempfile
from pathlib import Path
from time import perf_counter as clock
from types import SimpleNamespace

import numpy as np
import xarray as xr
from e05_live import size
from e05_work import D, mark, measure, read, sha

from ssta_model.archive import PROFILES, Collection
from ssta_model.services import Service


class Replay:
    service = Service.SCIENTIFIC
    _remaining = 0
    _busy = False

    def __init__(self, source):
        self._manifest = json.dumps(source.meta["execution"])
        self._runners = {}
        self.states = {}
        self.rows = source.summary()
        self.completed = 0
        for h in ("north", "south"):
            with (
                xr.open_dataset(source.path / f"geometry-{h}.nc") as g,
                source.open(h) as ds,
            ):
                data = {k: v.values for k, v in g.variables.items()}
                for phase in ("control", "B0"):
                    self._runners[phase + "/" + h] = SimpleNamespace(
                        data=data, months=[None, *self.rows]
                    )
                    self.states[phase, h] = ds[phase].values

    def check(self):
        pass

    def month(self, *, observe):
        assert observe is None
        self.completed += 1
        return list(self.rows.values())[self.completed - 1]

    def snapshot(self, phase, h):
        return self.states[phase, h][self.completed - 1].copy()


def replay():
    r = read(D / "live-reference.json")["result"]
    src = Collection(Path(r["path"]) / "archive", r["pin"])
    a = Replay(src)
    result = {k: [] for k in PROFILES}
    for order in [
        ("routine", "visual", "reference"),
        ("reference", "routine", "visual"),
        ("visual", "reference", "routine"),
    ]:
        for k in order:
            a.completed = 0
            with tempfile.TemporaryDirectory(dir=D) as tmp:
                path = Path(tmp) / "out"
                t = clock()
                out = Collection.create(path, a, profile=k)
                setup = clock() - t
                t = clock()
                pin = out.append(a, 12)
                write = clock() - t
                t = clock()
                view = Collection(path, pin)
                verify = clock() - t
                t = clock()
                fields = {}
                for h in ("north", "south"):
                    with view.open(h) as ds:
                        for phase in ("B0", "control"):
                            fields[phase, h] = ds[phase].values
                load = clock() - t
                for key, x in fields.items():
                    truth = a.states[key]
                    step = PROFILES[k][1]
                    np.testing.assert_array_equal(
                        x, np.rint(truth / step) * step if step else truth
                    )
                result[k].append(
                    dict(
                        size=size(path),
                        setup=setup,
                        write=write,
                        verify=verify,
                        load=load,
                    )
                )
    return result


if __name__ == "__main__":
    measure(
        "integration",
        "replay",
        replay,
        [
            sha(D / "live-reference.json"),
            sha("src/ssta_model/archive.py"),
            sha("experiments/e05_live.py"),
        ],
        __file__,
    )
    mark("integration", "verified")
