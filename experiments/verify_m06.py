"""Read-only M06 supplement. Never used to relax model input admission."""

import gzip
import json
from pathlib import Path

from ssta_model.artifact_retirement import verify_records
from ssta_model.file_identity import bounded_path, digest


def verify(root, *, required, records=None):
    """Check all donors and receipts, plus an optional original path/hash map."""
    registry = json.loads(bounded_path(root, "docs/m06_registry.json").read_text())
    path = bounded_path(root, "docs/archive/m06_retired.json.gz")
    if digest(path) != registry["ledger_sha256"]:
        raise ValueError("M06 ledger checksum mismatch")
    with gzip.open(path, "rt") as stream:
        ledger = json.load(stream)
    if ledger["status"] != "retired" or ledger["repository"] != "ssta-model":
        raise ValueError("Not an executed local retirement")
    expected = {}
    donors = {}
    retired = []
    for name, donor, sha, size, _, _, _, receipts in ledger["entries"]:
        if donors.setdefault(donor, (sha, size)) != (sha, size):
            raise ValueError("Conflicting donor identity")
        if not all(p in ledger["receipts"] for p in receipts):
            raise ValueError("Missing receipt pin")
        expected[name] = sha
        retired.append(
            dict(repository="ssta-model", path=name, sha256=sha, status="retired")
        )
    for name, (sha, size) in donors.items():
        p = bounded_path(root, name)
        if not p.is_file() or p.stat().st_size != size or digest(p) != sha:
            raise ValueError("Missing or changed donor: " + name)
    protected = {**ledger["receipts"], **required}
    for name, sha in protected.items():
        if name in ledger["receipts"] and ledger["receipts"][name] != sha:
            raise ValueError("Conflicting receipt pin: " + name)
        if digest(bounded_path(root, name)) != sha:
            raise ValueError("Changed protected file: " + name)
    for name, sha in (records or {}).items():
        if expected.setdefault(name, sha) != sha:
            raise ValueError("Wrong historical hash: " + name)
    for name in expected:
        p = bounded_path(root, name)
        if p.exists() and not p.is_file():
            raise ValueError("Non-file at original path: " + name)
    return verify_records(
        root,
        expected,
        repository="ssta-model",
        retired=retired,
        required_records=protected.keys() | donors.keys(),
    )


if __name__ == "__main__":
    from ssta_model.data.scientific import products

    pins = {k: v for h in ("north", "south") for k, v in products(h).items()}
    print(verify(Path(__file__).resolve().parents[1], required=pins))
