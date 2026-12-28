"""Verify predecessor transitions, then bind staged evidence and live publication."""

import hashlib
import sys

from a13 import LIVE, PLAN, REG, D, checksum, git, read, save
from a13 import verify as verify_inputs


def digest(spec):
    return hashlib.sha256(git("show", spec)).hexdigest()


def verify():
    assert (
        checksum(D / "declaration.json")
        == "7903d313406f7fed27ff50cdb7b0f2f3f5f6bce657da820dfc80eefe312c12c3"
    )
    inputs = read(D / "declaration.json")["inputs"]
    changes = {}
    for k in [*LIVE, REG]:
        assert checksum(D / "before" / k) == inputs[k]
    for k in LIVE:
        assert digest(PLAN["base"] + ":" + k) == inputs[k]
        changes[k] = [inputs[k], checksum(k)]
        inputs[k] = changes[k][1]
    verify_inputs(inputs)
    save(
        D / "transitions.json",
        dict(inputs_verified=len(inputs), authorized_live_changes=changes),
    )


def passed_count():
    import re

    return int(re.search(r"(\d+) passed", (D / "focused.log").read_text())[1])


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
    assert set(source) == set(
        LIVE
        + [
            "docs/a13_closure.json",
            "docs/a13_audit_register_closure.md",
            "experiments/a13.py",
            "experiments/seal_a13.py",
            "configs/a13.toml",
            "tests/test_a13.py",
        ]
    )
    assert not git("diff", "--name-only") and not git(
        "ls-files", "--others", "--exclude-standard"
    )
    assert "All checks passed!" in (D / "verifiedstyle.log").read_text()
    assert passed_count() == 117 and "1 skipped" in (D / "focused.log").read_text()
    assert "577 files already formatted" in (D / "verifiedstyle.log").read_text()
    assert all(
        checksum(k) == v for k, v in read(D / "reconciliation.json")["sha256"].items()
    )
    assert evidence["inputs_verified"] == read(D / "inventory.json")["verified"]
    assert read(D / "decision.json")["outcome"] == "B"
    products = {
        str(p): [checksum(p), p.stat().st_size] for p in D.rglob("*") if p.is_file()
    }
    save(
        D / "integrity.json",
        dict(
            stage="A13",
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
    verify_inputs({k: v[0] for k, v in data["products"].items()})
    save(
        D / "completion.json",
        dict(
            **data,
            published=head,
            verified_remote_main=remote,
            complete=True,
            clean=True,
            tests_passed=passed_count(),
            peak_rss_bytes=max(
                int(line.split()[0])
                for log in D.glob("*.log")
                for line in log.read_text().splitlines()
                if "maximum resident set size" in line
            ),
        ),
    )
    print(
        head,
        checksum(D / "completion.json"),
        sum(f.stat().st_size for f in D.rglob("*") if f.is_file()),
    )


if __name__ == "__main__":
    {"verify": verify, "seal": seal, "complete": complete}[sys.argv[1]]()
