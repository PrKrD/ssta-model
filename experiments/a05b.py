"""Freeze A05b and recover the pressure sufficient statistics."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
import numpy as np
import xarray as xr
from a05 import BASE, checksum, e, p

from ssta_model.analysis import pressure_span as span

D = Path("runs/a05b")
CFG = Path("configs/a05b.toml")
PLAN = tomllib.loads(CFG.read_text())


def freeze():
    f = BASE / "completion.json"
    assert checksum(f) == PLAN["receipt"]
    seal = p.read(f)
    assert (
        seal["published"]
        == seal["verified_remote_main"]
        == PLAN["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    assert (
        checksum(BASE / "declaration.json")
        == seal["products"][str(BASE / "declaration.json")][0]
    )
    inputs = p.read(BASE / "declaration.json")["inputs"]
    for k, (a, b) in seal["authorized_live_changes"].items():
        assert inputs[k] == a
        inputs[k] = b
    for k, v in [
        *seal["source"].items(),
        *((k, v[0]) for k, v in seal["products"].items()),
        (str(f), checksum(f)),
        (str(CFG), checksum(CFG)),
    ]:
        assert inputs.setdefault(k, v) == v
    a03.verify(inputs)
    D.mkdir()
    p.save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main == remote before additions",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"), flush=True)


def gram(h):
    cfg = e.annual_config(Path("."))["inputs"]
    g = np.zeros((574, 574))
    with (
        xr.open_dataset(cfg[h + "_basis"]) as ds,
        xr.open_dataset(span.RAW / "era5_mslp_original.nc", cache=False) as raw,
    ):
        for _, x, w in span.blocks(raw, ds, h):
            x *= w
            g += x @ x.T
    z = np.load(BASE / "pressure" / f"{h}.npz")
    span.check(np.linalg.eigvalsh(g / 573)[::-1], z["eigen"], rtol=1e-10, atol=1e-10)
    for i, ref in enumerate([*z["folds"], z["pc"]]):
        tr = span.ALL[span.FOLD != i]
        pc, _ = span.scores(g, span.MONTH, tr, 72)
        span.check(pc * np.sign((pc[tr] * ref[tr]).sum(0)), ref, rtol=0, atol=1e-10)
    with (D / f"{h}.npy").open("xb") as f:
        np.save(f, g)
    print(h, "Gram and six designs verified", flush=True)


if __name__ == "__main__":
    freeze()
    for h in ("north", "south"):
        gram(h)
