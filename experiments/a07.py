"""Freeze feedback evidence and check predecessor's read-only gates."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
import numpy as np
from a03 import checksum, read, save

D = Path("runs/a07")
CFG = Path("configs/a07.toml")
PLAN = tomllib.loads(CFG.read_text())
OBS = Path(a03.c.OBSERVATIONS)
check = np.testing.assert_allclose


def freeze():
    f = Path("runs/a06/completion.json")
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
        *Path("docs").glob("o0*.md"),
        *Path("docs").glob("a0[1-6]*.md"),
        *Path("docs").glob("v0[24]*.md"),
        Path("docs/scientific_data_retention_policy.md"),
    ]:
        add(k)
    registry = Path("configs/m04_scientific_sources.json")
    add(registry)
    for z in read(registry).values():
        if z["local"].startswith("data/raw/atmosphere/era5_"):
            add(z["local"], z["sha256"])
    for k in [
        Path("data/processed/era5_ssta_manifest.json"),
        Path("runs/notation_standardisation/notes.txt"),
        Path("data/raw/notes/MLheat-subduction-updated.pdf"),
        *Path("docs").glob("v03*.md"),
        *Path("src/ssta_model").rglob("*.py"),
    ]:
        add(k)
    add(
        "data/raw/78c42a1ddf5ba77c929fd589ff5d3c61.nc",
        read(Path("data/processed/era5_ssta_manifest.json"))["source_sha256"],
    )
    g = Path("runs/scientific_analysis/v03g_surface_feedback")
    add(g / "integrity.json")
    for name in [
        "feedback_audit.json",
        "coefficients/north.nc",
        "coefficients/south.nc",
        "external_inputs.json",
    ]:
        k = str(g / name)
        add(k, read(g / "integrity.json")[k])
    a03.verify(inputs)
    D.mkdir()
    save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean base == remote before A07 additions",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"))


if __name__ == "__main__":
    freeze()
