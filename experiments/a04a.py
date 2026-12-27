"""Run frozen A04a synthetic cases in a fresh directory, never historical writers."""

import argparse
import json
import resource
import shutil
import time
from pathlib import Path

import numpy as np

from ssta_model.analysis import attenuation as a
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.prepare import checksum

BASE = Path("runs/a04a")


def save(path, data):
    with path.open("x") as out:
        json.dump(data, out, allow_nan=False, default=lambda v: v.item())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage")
    name = parser.parse_args().stage
    if not __debug__ or not name.isidentifier() or shutil.disk_usage(".").free < 21e9:
        raise ValueError("Require assertions, simple fresh name and space")
    start = time.perf_counter()
    dec = BASE / "declaration.json"
    assert (
        checksum(dec)
        == "7bf10a3df1971c7fbdb40f994b88bb4cd89bbf82049c23a579a6f36267b6313c"
    )
    declaration = json.loads(dec.read_bytes())
    for k, v in declaration["inputs"].items():
        if checksum(Path(k)) != v:
            raise ValueError(k)
    out = BASE / name
    out.mkdir()
    kernel, build = load_kernel(BASE / "build")
    assert (
        build["implementation"]
        == json.loads((BASE / "build.json").read_bytes())["implementation"]
    )
    save(out / "build.json", build)
    save(out / "bounded.json", a.bounded())
    audit = a.reproduce(kernel)
    save(out / "audit.json", audit)
    print("Audit passed", flush=True)
    with (out / "modes.jsonl").open("x") as log:
        for i, row in enumerate(a.matrix(declaration["plan"], kernel)):
            print(
                json.dumps(row, allow_nan=False, default=lambda v: v.item()),
                file=log,
                flush=True,
            )
            if i % 50 == 0:
                print(i, flush=True)
    with (out / "patches.jsonl").open("x") as log:
        for i, (row, fields) in enumerate(a.patches(kernel)):
            np.savez_compressed(out / f"patch{i}.npz", fields=fields)
            print(
                json.dumps(row, allow_nan=False, default=lambda v: v.item()),
                file=log,
                flush=True,
            )
    for k, v in declaration["inputs"].items():
        if checksum(Path(k)) != v:
            raise ValueError(k)
    save(
        out / "receipt.json",
        dict(
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(p): checksum(p) for p in out.iterdir()},
            sources={
                str(p): checksum(p) for p in [Path(__file__), Path(a.__file__), dec]
            },
        ),
    )


if __name__ == "__main__":
    main()
