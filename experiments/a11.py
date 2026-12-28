"""Freeze historical evidence before A11 statistical sensitivity work."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
from a03 import checksum, read, save

D = Path("runs/a11")
CFG = Path("configs/a11.toml")
PLAN = tomllib.loads(CFG.read_text())
O02 = Path(a03.c.O02)


def freeze():
    f = Path("runs/a10/completion.json")
    assert checksum(f) == PLAN["receipt"]
    s = read(f)
    assert (
        s["complete"]
        and s["published"]
        == s["verified_remote_main"]
        == PLAN["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    inputs = read(f.with_name("declaration.json"))["inputs"]
    for k, (old, new) in s["authorized_live_changes"].items():
        assert inputs[k] == old
        inputs[k] = new

    def add(k, v=None):
        v = v or checksum(k)
        assert inputs.setdefault(str(k), v) == v, k

    for k, v in s["source"].items():
        add(k, v)
    for k, v in s["products"].items():
        add(k, v[0])
    for k in [f, CFG]:
        add(k)
    for k, v in read(O02 / "integrity.json").items():
        if k.startswith(str(O02) + "/") and (
            "eof_" in k or k.endswith("observed_basis_projections.json")
        ):
            add(k, v)
    a03.verify(inputs)
    D.mkdir()
    save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main matched remote before A11",
            unavailable="Archived L native histories, F0 bulk and dense B states outside two months not required",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"))


if __name__ == "__main__":
    freeze()
