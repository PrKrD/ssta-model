"""Freeze A10 inputs; authenticate Q2b/Q3 before alternative accounting."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
from a03 import checksum, read, save

from ssta_model.analysis import ecco_match as em

D = Path("runs/a10")
Q = em.OUT / "final"
B = em.Q
CFG = Path("configs/a10.toml")
PLAN = tomllib.loads(CFG.read_text())


def freeze():
    f = Path("runs/a09/completion.json")
    assert checksum(f) == PLAN["receipt"]
    s = read(f)
    assert (
        s["published"]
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
    for k in [f, CFG, Q / "receipt.json", B / "outputs.json"]:
        add(k)
    assert checksum(Q / "receipt.json") == PLAN["q3"]
    for folder, file in [(Q, "receipt.json"), (B, "outputs.json")]:
        for k, v in read(folder / file)["files"].items():
            add(folder / k, v)
    for group in [
        read(Q / "receipt.json")["sources"],
        read(Q / "inputs.json")["files"],
        read(B / "inputs.json")["files"],
        read(B / "sources.json"),
    ]:
        for k, v in group.items():
            add(k, v)
    a03.verify(inputs)
    D.mkdir()
    save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main matched remote before A10",
            unavailable="oceFWflx not supplied; no archived endpoints needed",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"))


if __name__ == "__main__":
    freeze()
