"""Exact, authorized live-document versions; never exempt scientific paths."""

import hashlib
import subprocess

from ssta_model.data.prepare import checksum

REVISION = "d3064450863e37f26c9782d8bd186f9944815a62"
HISTORICAL = {
    "AGENTS.md": "1c94f2eb8d07f6c0acbd22388ff220479a63eff63510478a9cc306335fd8f880",
    "docs/model_data_and_process_provenance.md": "119139ad899e4331ab77a40300ad9d995c10711b222b8b287c57ce0eaa51d5f5",
}


def document_versions(root):
    """Capture two explicit current versions after verifying historical Git bytes."""
    versions = {}
    for path, digest in HISTORICAL.items():
        original = subprocess.check_output(
            ["git", "show", f"{REVISION}:{path}"], cwd=root
        )
        if hashlib.sha256(original).hexdigest() != digest:
            raise ValueError(f"Historical document bytes differ: {path}")
        versions[path] = {
            "historical_revision": REVISION,
            "historical_sha256": digest,
            "current_sha256": checksum(root / path),
            "authorization": "V04-F specification and provenance Section 25; maintained live documents, not replacement execution evidence",
        }
    return versions


def verify_versioned_records(root, records, versions):
    """Verify every record; substitutions require exact path and both exact hashes."""
    for path, expected in records.items():
        actual = checksum(root / path)
        if actual == expected:
            continue
        version = versions.get(path)
        if (
            path not in HISTORICAL
            or version is None
            or version["historical_revision"] != REVISION
            or expected != HISTORICAL[path]
            or version["historical_sha256"] != expected
            or version["current_sha256"] != actual
        ):
            raise ValueError(f"Protected/input file changed: {path}")
        original = subprocess.check_output(
            ["git", "show", f"{REVISION}:{path}"], cwd=root
        )
        if hashlib.sha256(original).hexdigest() != expected:
            raise ValueError(f"Historical evidence changed: {path}")
