"""Verify predecessor transitions, then bind staged evidence and live publication."""

import hashlib
import sys

from a14 import DOCS, LIVE, PLAN, D, checksum, git, read, save
from a14 import verify as verify_inputs


def digest(spec):
    return hashlib.sha256(git("show", spec)).hexdigest()


def verify():
    assert (
        checksum(D / "declaration.json")
        == "3d614d980746b88f2c62a126e8845180b30205f5e286859173c969d787ea7970"
    )
    inputs = read(D / "declaration.json")["inputs"]
    changes = {}
    for k in LIVE:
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

    return int(re.search(r"(\d+) passed", (D / "regression.log").read_text())[1])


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
            "docs/a14_index.json",
            *map(str, DOCS),
            "experiments/a14_evidence.py",
            "experiments/a14.py",
            "experiments/seal_a14.py",
            "configs/a14.toml",
            "tests/test_a14.py",
        ]
    )
    assert not git("diff", "--name-only") and not git(
        "ls-files", "--others", "--exclude-standard"
    )
    assert "All checks passed!" in (D / "verifiedstyle.log").read_text()
    assert passed_count() == 243
    assert all(
        word not in (D / "regression.log").read_text()
        for word in ("failed", "skipped", "ERROR")
    )
    assert all(
        source[k] == v for k, v in read(D / "decision.json")["documents"].items()
    )
    assert (
        source["configs/a14.toml"]
        == read(D / "declaration.json")["inputs"]["configs/a14.toml"]
    )
    assert "files already formatted" in (D / "verifiedstyle.log").read_text()
    assert evidence["inputs_verified"] == read(D / "inventory.json")["verified"]
    assert read(D / "decision.json")["outcome"] in ("A", "B")
    products = {
        str(p): [checksum(p), p.stat().st_size] for p in D.rglob("*") if p.is_file()
    }
    save(
        D / "integrity.json",
        dict(
            stage="A14",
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
