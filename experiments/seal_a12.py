"""Verify predecessor transitions, then bind staged evidence and live publication."""

import hashlib
import subprocess
import sys

from a12 import PLAN, D, a03, checksum, read, save


def git(*args):
    return subprocess.check_output(["git", *args])


def digest(spec):
    return hashlib.sha256(git("show", spec)).hexdigest()


def verify():
    assert (
        checksum(D / "declaration.json")
        == "c2a910cb022aa9ff5416638d7fe64b9945d5e57ea2fb81f0774954950f6e8041"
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
    assert "362 passed" in (D / "regression.log").read_text()
    assert "All checks passed!" in (D / "verifiedstyle.log").read_text()
    checks = read(D / "checks.json")
    assert checks["historical"] == 192 and checks["max_se"] < 5
    assert checks["windows"] == 968 and checks["expectations"] == 1152
    assert evidence["inputs_verified"] == len(read(D / "declaration.json")["inputs"])
    for name in ("historical", "sensitivity", "windows", "simulation"):
        for suffix in (".pdf", ".png", "_preview.png"):
            assert (D / "figures" / (name + suffix)).stat().st_size > 1000
    products = {
        str(p): [checksum(p), p.stat().st_size] for p in D.rglob("*") if p.is_file()
    }
    save(
        D / "integrity.json",
        dict(
            stage="A12",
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
            tests_passed=362,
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
