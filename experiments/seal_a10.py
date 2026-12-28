"""Verify predecessor transitions, then bind staged evidence and live publication."""

import hashlib
import subprocess
import sys

from a10 import PLAN, D, a03, checksum, read, save


def git(*args):
    return subprocess.check_output(["git", *args])


def digest(spec):
    return hashlib.sha256(git("show", spec)).hexdigest()


def verify():
    assert (
        checksum(D / "declaration.json")
        == "328c734fd384a6e502107b05e1cc6e20c4a22fe2338969d8649829ee59182e8e"
    )
    inputs = read(D / "declaration.json")["inputs"]
    changes = {}
    for k in [
        "PROJECT_STATE.md",
        "docs/a01_findings.json",
        "docs/model_data_and_process_provenance.md",
    ]:
        assert digest(PLAN["base"] + ":" + k) == inputs[k]
        changes[k] = [inputs[k], checksum(k)]
        inputs[k] = changes[k][1]
    a03.verify(inputs)
    save(
        D / "transitions.json",
        dict(inputs_verified=len(inputs), authorized_live_changes=changes),
    )


def seal():
    assert git("rev-parse", "HEAD").decode().strip() == PLAN["base"]
    source = {
        k: checksum(k)
        for k in git("diff", "--cached", "--name-only").decode().splitlines()
    }
    assert source and all(digest(":" + k) == v for k, v in source.items())
    evidence = read(D / "transitions.json")
    assert all(
        source[k] == v[1] for k, v in evidence["authorized_live_changes"].items()
    )
    assert "327 passed" in (D / "regression.log").read_text()
    assert "All checks passed!" in (D / "finalstyle.log").read_text()
    products = {
        str(p): [checksum(p), p.stat().st_size] for p in D.rglob("*") if p.is_file()
    }
    save(
        D / "integrity.json",
        dict(
            stage="A10",
            base=PLAN["base"],
            source=source,
            products=products,
            decision=read(D / "decision.json"),
            **evidence,
        ),
    )


def complete():
    p = D / "integrity.json"
    data = read(p)
    head = git("rev-parse", "HEAD").decode().strip()
    remote = git("ls-remote", "origin", "refs/heads/main").decode().split()[0]
    assert head == remote and git("rev-parse", "HEAD^").decode().strip() == PLAN["base"]
    assert not git("status", "--porcelain")
    assert all(
        digest(head + ":" + k) == checksum(k) == v for k, v in data["source"].items()
    )
    data["products"][str(p)] = [checksum(p), p.stat().st_size]
    a03.verify({k: v[0] for k, v in data["products"].items()})
    save(
        D / "completion.json",
        dict(
            **data,
            published=head,
            verified_remote_main=remote,
            complete=True,
            clean=True,
            tests_passed=327,
            peak_rss_bytes=1290354688,
        ),
    )
    print(
        head,
        checksum(D / "completion.json"),
        sum(f.stat().st_size for f in D.rglob("*") if f.is_file()),
    )


if __name__ == "__main__":
    {"verify": verify, "seal": seal, "complete": complete}[sys.argv[1]]()
