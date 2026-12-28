"""Freeze incoming-water evidence and check predecessor's read-only gates."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
import numpy as np
from a03 import checksum, read, save

D = Path("runs/a09")
CFG = Path("configs/a09.toml")
PLAN = tomllib.loads(CFG.read_text())
OBS = Path(a03.c.OBSERVATIONS)
check = np.testing.assert_allclose


def freeze():
    f = Path("runs/a08/completion.json")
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
    for folder, pub, key in [
        (A, "postseal_verification_manifest", "core_integrity_manifest_sha256"),
        (B, "postseal_publication_evidence", "integrity_manifest_sha256"),
        (C, "publication_receipt", "integrity_manifest_sha256"),
        (RAW, "publication_receipt", "integrity_manifest_sha256"),
    ]:
        p = folder / (pub + ".json")
        if folder in [A, B]:
            q = folder / "publication_record.json"
            add(q)
            add(
                p,
                read(q)[
                    "verification_manifest_sha256"
                    if folder == A
                    else "postseal_evidence_sha256"
                ],
            )
        else:
            add(p)
        add(folder / "integrity.json", read(p)[key])
        for k, v in read(folder / "integrity.json").items():
            if k.startswith(str(folder) + "/"):
                add(k, v)
    for k in Path("configs").glob("v04*.toml"):
        add(k)
    p = EXCHANGE / "completion_receipt.json"
    add(p)
    for k, v in read(p)["evidence_sha256"].items():
        add(EXCHANGE / k, v)
    for k in [
        Path("experiments/analyse_a08.py"),
        Path("experiments/a03.py"),
        Path("experiments/a06.py"),
        Path("experiments/analyse_a04b.py"),
    ]:
        add(k)
    a03.verify(inputs)
    D.mkdir()
    save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main == live remote before A09",
            unavailable="O1 no independent deep rapid matches; M02 F0 and archived L bulk not used",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"))


ROOT = Path("runs/scientific_analysis")
A, B, C, RAW, EXCHANGE = [
    next(ROOT.glob("v04" + k))
    for k in ["a_*", "b_*", "c_statistical_subsurface_memory", "d_un*", "o_ver*"]
]
if __name__ == "__main__":
    freeze()
