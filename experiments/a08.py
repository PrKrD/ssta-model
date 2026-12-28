"""Freeze transport evidence and check predecessor's read-only gates."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
import numpy as np
from a03 import checksum, read, save

D = Path("runs/a08")
CFG = Path("configs/a08.toml")
PLAN = tomllib.loads(CFG.read_text())
OBS = Path(a03.c.OBSERVATIONS)
check = np.testing.assert_allclose


def freeze():
    f = Path("runs/a07/completion.json")
    assert checksum(f) == PLAN["receipt"]
    seal = read(f)
    assert (
        seal["published"]
        == seal["verified_remote_main"]
        == PLAN["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    prior = f.with_name("declaration.json")
    assert checksum(prior) == seal["products"][str(prior)][0]
    inputs = read(prior)["inputs"]
    for k, (a, b) in seal["authorized_live_changes"].items():
        assert inputs[k] == a
        inputs[k] = b

    def add(k, v=None):
        v = v or checksum(k)
        assert inputs.setdefault(str(k), v) == v

    for k, v in seal["source"].items():
        add(k, v)
    for k, v in seal["products"].items():
        add(k, v[0])
    for k in [
        f,
        CFG,
        Path("AGENTS.md"),
        *Path("docs").glob("*.md"),
        *Path("src/ssta_model").rglob("*.py"),
    ]:
        add(k)
    for d, receipt in [(G, "publication_receipt"), (G2, "completion_receipt")]:
        p = d / (receipt + ".json")
        add(p)
        assert read(p)["complete"]
        add(d / "integrity.json", read(p)["final_integrity_sha256"])
        for k, v in read(d / "integrity.json").items():
            if k.startswith(str(d) + "/"):
                add(k, v)
    for name in ["B0", "D0"]:
        folder = (
            Path("runs/scientific_analysis")
            / read(G2 / "model_input_index.json")[name]["original_directory"].split(
                "/"
            )[-1]
        )
        p = folder / "integrity.json"
        add(p)
        for k, v in read(p).items():
            if (
                "/" + name + "/" in k and k.endswith(("states.nc", "tendencies.nc"))
            ) or "/initial_" in k:
                add(k, v)
    for p in [
        a03.GRID,
        a03.OVER,
        OBS,
        *Path("runs/a03/primary").glob("*.npz"),
        Path(
            "runs/scientific_analysis/v03e_transport_boundary_diagnosis/common_support_classification.nc"
        ),
    ]:
        add(p)
    a03.verify(inputs)
    D.mkdir()
    save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main == live origin/main before A08",
            retired="M02 F0 bulk; L archived fields not requested",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"))


G2, G = sorted(Path("runs/scientific_analysis").glob("v04g*"))
if __name__ == "__main__":
    freeze()
