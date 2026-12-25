"""Exact M04 original scientific source identities and local storage paths."""

import json
from pathlib import Path

from ssta_model.artifact_retirement import bounded_path, digest

REGISTRY = "configs/m04_scientific_sources.json"


def scientific_source(root: Path, original: str) -> Path:
    """Resolve a declared original path without consulting the archived tree."""
    row = json.loads((root / REGISTRY).read_text())[original]
    path = bounded_path(root, row["local"])
    if not path.is_relative_to(root / "data") or not path.is_file():
        raise FileNotFoundError(f"Required M04 source is not local: {path}")
    return path


def verify_original_sources(root: Path) -> int:
    """Check all migrated and already-local sources against their original bytes."""
    records = json.loads((root / REGISTRY).read_text())
    for original, row in records.items():
        path = scientific_source(root, original)
        if path.stat().st_size != row["bytes"] or digest(path) != row["sha256"]:
            raise ValueError(f"Original M04 source fingerprint differs: {original}")
    return len(records)
