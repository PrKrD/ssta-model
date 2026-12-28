"""Read-only evidence reconciliation. Generated records are exclusive creates."""

import hashlib
import json
import re
import shutil
import subprocess
import sys
import tomllib
from collections import Counter
from pathlib import Path

from a03 import checksum, read, save, verify

from ssta_model.artifact_retirement import policy

D = Path("runs/a13")
CFG = Path("configs/a13.toml")
PLAN = tomllib.loads(CFG.read_text())
REG = "docs/a01_findings.json"
LIVE = ["PROJECT_STATE.md", "docs/model_data_and_process_provenance.md"]
BASE = PLAN["base"]
LEDGER = Path("docs/a13_closure.json")
REPORT = Path("docs/a13_audit_register_closure.md")
IDS = [f"F{i:02}" for i in range(1, 21)]


def git(*args):
    return subprocess.check_output(["git", *args])


def digest(b):
    return hashlib.sha256(b).hexdigest()


def validate_original(rows, audit):
    lines = [x for x in audit.splitlines() if re.match(r"^\| F\d\d ", x)]
    assert [x["finding"] for x in rows] == IDS and len(lines) == 20
    for x, line in zip(rows, lines, strict=True):
        assert (
            line.strip()
            == "| {finding} {severity} · {confidence} | {external} | {investigation} |".format(
                **x
            )
        )


def freeze(audit):
    assert git("branch", "--show-current").strip() == b"main"
    assert (
        git("rev-parse", "HEAD").decode().strip()
        == BASE
        == git("ls-remote", "origin", "refs/heads/main").decode().split()[0]
    )
    assert not git("diff", "--name-only") and not git("diff", "--cached", "--name-only")
    assert checksum(audit) == PLAN["audit"] == read(Path(REG))["sha256"]
    assert checksum(REG) == PLAN["register"]
    validate_original(read(Path(REG))["rows"], audit.read_text())
    root = Path("runs/a12")
    f = root / "completion.json"
    assert checksum(f) == PLAN["receipt"]
    s = read(f)
    assert (
        s["complete"]
        and s["clean"]
        and s["published"] == s["verified_remote_main"] == BASE
    )
    integ = read(root / "integrity.json")
    integ["products"][str(root / "integrity.json")] = [
        checksum(root / "integrity.json"),
        (root / "integrity.json").stat().st_size,
    ]
    assert all(s[k] == v for k, v in integ.items())
    t = read(root / "transitions.json")
    inputs = read(root / "declaration.json")["inputs"]
    assert t["inputs_verified"] == s["inputs_verified"] == len(inputs)
    assert t["authorized_live_changes"] == s["authorized_live_changes"]
    for k, (old, new) in t["authorized_live_changes"].items():
        assert old == inputs[k] == digest(git("show", s["base"] + ":" + k))
        assert new == digest(git("show", BASE + ":" + k))
        inputs[k] = new

    def add(k, v=None):
        value = v or checksum(k)
        assert inputs.setdefault(str(k), value) == value, k

    for k, v in s["source"].items():
        assert digest(git("show", BASE + ":" + k)) == v
        add(k, v)
    for k, (v, size) in s["products"].items():
        assert Path(k).stat().st_size == size
        add(k, v)
    for k in [
        CFG,
        f,
        "AGENTS.md",
        *Path("docs").glob("*.md"),
        *Path("docs").glob("m02*.json"),
        *Path("runs").glob("a[01]*/completion.json"),
        *Path("runs").glob("a[01]*/closeout.json"),
        *Path("runs/maintenance").glob("m0*/*receipt.json"),
        *Path("runs/maintenance").glob("m03*/archive_manifest.json"),
        *Path("runs/maintenance").glob("m03*/execution_ledger.jsonl"),
    ]:
        add(k)
    D.mkdir()
    for k in [*LIVE, REG]:
        p = D / "before" / k
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(k, p)
        assert checksum(p) == inputs[k] == digest(git("show", BASE + ":" + k))
    save(
        D / "declaration.json",
        dict(
            plan=PLAN,
            inputs=inputs,
            free=shutil.disk_usage(".").free,
            preflight="clean main at live origin before A13; new A13 sources only",
            outputs=sorted(p.name for p in Path("runs").glob("a[01]*") if p.is_dir()),
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"))


def inventory():
    inputs = read(D / "declaration.json")["inputs"]
    verify(inputs)
    versions = []
    for sha in (
        git("log", "--reverse", "--format=%H", BASE, "--", REG).decode().splitlines()
    ):
        raw = git("show", sha + ":" + REG)
        rows = json.loads(raw)["rows"]
        assert [x["finding"] for x in rows] == IDS
        for x, y in zip(rows, read(Path(REG))["rows"], strict=True):
            for k in ["severity", "confidence", "external", "investigation"]:
                assert x[k] == y[k]
        versions.append(dict(commit=sha, sha256=digest(raw), rows=rows))
    assert versions[-1]["sha256"] == PLAN["register"]
    save(D / "history.json", versions)
    m = policy(Path("."))["ledger"]["entries"]
    p = next(Path("runs/maintenance").glob("m03*"))
    a = read(p / "archive_manifest.json")["files"]
    journal = [
        json.loads(line)
        for line in (p / "execution_ledger.jsonl").read_text().splitlines()
    ]
    assert len(m) == 2494 and len(a) == len(journal) == 3990
    assert len({(e["repository"], e["path"]) for e in m}) == len(m)
    assert len({e["destination"] for e in a}) == len(a)
    assert {e["destination"]: e["sha256"] for e in a} == {
        e["destination"]: e["sha256"] for e in journal
    }
    for records, key in [(m, "path"), (a, "original_relative_path")]:
        for e in records:
            assert re.fullmatch("[0-9a-f]{64}", e["sha256"])
            if e["repository"] == "ssta-model":
                path = Path(e[key])
                assert not path.is_absolute() and ".." not in path.parts
                assert not path.exists(), path
    save(
        D / "inventory.json",
        dict(
            verified=len(inputs),
            versions=len(versions),
            retired=Counter(x["class_id"] for x in m),
            archived=Counter(x["category"] for x in a),
            journal=Counter(x["status"] for x in journal),
        ),
    )
    print(read(D / "inventory.json"))


def validate(data, report):
    assert data["register"] == REG
    assert (
        data["outcome"] == "B"
        and data["ready_for_A14"] is True
        and data["next"] == "A14"
    )
    assert "Outcome B" in report and "Next: A14" in report
    assert set(data["readiness"]) == set("ABCDEFG")
    assert all(
        f"**{key}.** {value}." in report for key, value in data["readiness"].items()
    )
    assert len(data["additional"]) == 6
    for _, ids, limit, owner in data["additional"]:
        assert set(ids.split()) <= set(IDS) and limit and owner
    rows = data["rows"]
    assert [r["finding"] for r in rows] == IDS
    assert set(data["counts"]) == set(PLAN["classes"])
    assert Counter(r["disposition"] for r in rows) == Counter(data["counts"])
    assert not data["counts"]["blocker"] and sum(data["counts"].values()) == 20
    lines = [
        line
        for line in report.splitlines()
        if line.startswith("| F") and line[3:5].isdigit()
    ]
    assert len(lines) == 20
    for r, line in zip(rows, lines, strict=True):
        assert (
            line
            == "| {finding} | {title} | {disposition} | {evidence} | {owner}: {action} |".format(
                **r
            )
        )
        assert all(
            r[k]
            for k in (
                "missing",
                "wording",
                "historical",
                "owner",
                "action",
                "references",
                "studies",
            )
        )
        assert r["gate"] in {
            "specification",
            "claim",
            "engineering",
            "replay",
            "V05",
            "long",
        }
        assert r["category"] in {"science", "engineering"}
        for study in r["studies"]:
            assert any(p.startswith("docs/" + study + "_") for p in r["references"])
        # Local products are authenticated separately in reconcile().
        assert all(
            Path(p).is_file() for p in r["references"] if not p.startswith("runs/")
        )
        if r["disposition"] == "corrected":
            assert r["finding"] in ("F10", "F11")
        if r["disposition"] == "deferred engineering":
            assert r["owner"].startswith("E")


def reconcile():
    data = read(LEDGER)
    validate(data, REPORT.read_text())
    inputs = read(D / "declaration.json")["inputs"]
    versions = read(D / "history.json")
    assert (
        len(versions) == 19
        and versions[0]["sha256"]
        == "2bbf6a8f11349193602d355b33374dae7592be0013a0e77e353b80cb72e136f2"
    )
    assert versions[-1]["rows"] == read(Path(REG))["rows"]
    assert checksum(REG) == PLAN["register"]
    refs = {}
    for i, r in enumerate(data["rows"]):
        r["history"] = []
        for v in versions:
            row = v["rows"][i]
            assert row["finding"] == r["finding"]
            if not r["history"] or r["history"][-1]["row"] != row:
                r["history"].append(dict(commit=v["commit"], row=row))
        r["prior"] = versions[-1]["rows"][i]
        for k in r["references"]:
            if k not in refs:
                refs[k] = (
                    inputs[k] if k in inputs else digest(git("show", BASE + ":" + k))
                )
                assert checksum(k) == refs[k]
    save(D / "reconciliation.json", dict(**data, sha256=refs))
    del data["rows"]
    save(D / "decision.json", data)
    print(len(refs), data["counts"], sys.version, checksum(LEDGER), checksum(REPORT))


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze(Path(sys.argv[2]))
    else:
        {"inventory": inventory, "reconcile": reconcile}[sys.argv[1]]()
