"""Exact M04 original scientific source identities and local storage paths."""

import json
import os
import shutil
from pathlib import Path

from ssta_model.artifact_retirement import bounded_path, digest

REGISTRY = "configs/m04_scientific_sources.json"


REGISTRY_SHA256 = "488dc5478ef8066afceb4631aa2c813e58a403420d7ea7aedffe48ac5762c36c"


def required_data_file(root, name):
    """Exact logical data identity. No alias, path search or symlink fallback."""
    if not name.startswith("data/") or name.startswith(
        ("data/temp/", "data/external/")
    ):
        raise ValueError("Expected canonical data path")
    base = Path(os.environ.get("SSTA_DATA_ROOT") or root / "data")
    if (
        not base.is_absolute()
        or ".." in base.parts
        or any(p.is_symlink() for p in (base, *base.parents))
    ):
        raise ValueError("Expected absolute, non-symlink data root")
    path = bounded_path(base, name[5:])
    if base != root / "data" and bounded_path(root, name).exists():
        raise ValueError("Ambiguous competing data locations")
    if not path.is_file():
        raise FileNotFoundError(name)
    return path


def verified_data_path(root, name, size, sha256, *, output_bytes=0):
    path = required_data_file(root, name)
    if path.stat().st_size != size or digest(path) != sha256:
        raise ValueError(f"Original source fingerprint differs: {name}")
    if output_bytes < 0 or shutil.disk_usage(root).free < output_bytes:
        raise OSError("Insufficient output capacity")
    return path


def scientific_source(root: Path, original: str) -> Path:
    """Resolve a declared original path without consulting the archived tree."""
    root = Path(root).resolve()
    registry = bounded_path(root, REGISTRY)
    if digest(registry) != REGISTRY_SHA256:
        raise ValueError("M04 registry fingerprint changed")
    row = json.loads(registry.read_text())[original]
    if row.get("original", original) != original:
        raise ValueError("Incorrect M04 mapping")
    return verified_data_path(root, row["local"], row["bytes"], row["sha256"])


def verify_original_sources(root: Path) -> int:
    """Check all migrated and already-local sources against their original bytes."""
    records = json.loads(bounded_path(root, REGISTRY).read_text())
    if not records:
        raise ValueError("Empty M04 registry")
    for original in records:
        scientific_source(root, original)
    return len(records)
