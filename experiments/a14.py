"""Offline A14 evidence checks, never a model run."""

import shutil
import sys
import tomllib
from pathlib import Path

from a13 import (
    LIVE,
    REG,
    checksum,
    digest,
    git,
    read,
    save,
    validate,
    validate_original,
    verify,
)

D = Path("runs/a14")
P = Path("runs/a13")
CFG = Path("configs/a14.toml")
PLAN = tomllib.loads(CFG.read_text())
BASE = PLAN["base"]
DOCS = [
    Path("docs/a14_" + x + ".md")
    for x in [
        "scientific_synthesis",
        "model_specification",
        "engineering_handoff",
        "future_research_design",
    ]
]


def freeze(audit, notes):
    assert git("branch", "--show-current").strip() == b"main"
    assert (
        git("rev-parse", "HEAD").decode().strip()
        == BASE
        == git("ls-remote", "origin", "refs/heads/main").decode().split()[0]
    )
    assert not git("diff", "HEAD", "--name-only")
    assert checksum(audit) == PLAN["audit"] and checksum(notes) == PLAN["notes"]
    validate_original(read(Path(REG))["rows"], audit.read_text())
    ledger = read(Path("docs/a13_closure.json"))
    validate(ledger, Path("docs/a13_audit_register_closure.md").read_text())
    assert [
        ledger["counts"][k]
        for k in (
            "corrected",
            "answered",
            "limitation",
            "partial",
            "deferred engineering",
            "blocker",
        )
    ] == [2, 6, 7, 3, 2, 0]
    assert checksum(P / "completion.json") == PLAN["receipt"]
    receipt = read(P / "completion.json")
    assert (
        receipt["published"] == receipt["verified_remote_main"] == BASE
        and receipt["clean"]
        and receipt["complete"]
    )
    integrity = read(P / "integrity.json")
    f = P / "integrity.json"
    integrity["products"][str(f)] = [checksum(f), f.stat().st_size]
    assert all(receipt[k] == v for k, v in integrity.items())
    assert (
        receipt["decision"]["counts"] == ledger["counts"]
        and receipt["decision"]["outcome"] == "B"
    )
    inputs = read(P / "declaration.json")["inputs"]
    t = read(P / "transitions.json")
    assert len(inputs) == t["inputs_verified"] == receipt["inputs_verified"]
    assert t["authorized_live_changes"] == receipt["authorized_live_changes"]
    for k, (old, new) in t["authorized_live_changes"].items():
        assert (
            old
            == inputs[k]
            == checksum(P / "before" / k)
            == digest(git("show", receipt["base"] + ":" + k))
        )
        assert new == digest(git("show", BASE + ":" + k))
        inputs[k] = new
    for k, (sha, size) in receipt["products"].items():
        assert Path(k).stat().st_size == size and checksum(k) == sha
        inputs[k] = sha
    for k, v in receipt["source"].items():
        assert checksum(k) == digest(git("show", BASE + ":" + k)) == v
        inputs[k] = v
    for k in [
        CFG,
        P / "completion.json",
        "runs/notation_standardisation/notes.txt",
        *git("ls-files", "src", "configs", "docs", "tests").decode().splitlines(),
    ]:
        if str(k) not in inputs:
            inputs[str(k)] = checksum(k)
    D.mkdir()
    for k in LIVE:
        dest = D / "before" / k
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(k, dest)
        assert checksum(dest) == inputs[k]
    save(
        D / "declaration.json",
        dict(
            plan=PLAN,
            inputs=inputs,
            free=shutil.disk_usage(".").free,
            outputs=sorted(x.name for x in D.parent.iterdir() if x.is_dir()),
            preflight="clean main at origin before A14; new review files only",
        ),
    )
    print(checksum(D / "declaration.json"), len(inputs), flush=True)
    verify(inputs)
    save(
        D / "inventory.json",
        dict(verified=len(inputs), a13=receipt["decision"], python=sys.version),
    )


if __name__ == "__main__":
    freeze(*map(Path, sys.argv[1:]))
