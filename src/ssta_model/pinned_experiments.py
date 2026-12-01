"""Explicit protected scientific exports, independent of preview history epochs."""

import json
import re
import tomllib
from pathlib import Path

from ssta_model.data.prepare import checksum
from ssta_model.paths import pinned_root


def pinned_entries(root, *, visible_only=False):
    """Keep archived scientific registrations in preservation inventories.

    Only viewer routes request visible entries. Archiving does not change package
    paths, manifests, verification or the disposable preview namespace.
    """
    root = Path(root).resolve()
    config = root / "configs/pinned_experiments.toml"
    if not config.is_file():
        return {}
    catalog = tomllib.loads(config.read_text())
    result = catalog.get("experiments", {})
    archived = catalog.get("archived", {})
    if result.keys() & archived.keys():
        raise ValueError("Duplicate visible and archived scientific registration")
    if not visible_only:
        result = {**result, **archived}
    protected = pinned_root(root)
    for key, entry in result.items():
        directory = root / entry["directory"]
        if (
            not re.fullmatch(r"[a-z][a-z0-9_]*", key)
            or not directory.is_relative_to(protected)
            or directory.resolve() != directory.absolute()
        ):
            raise ValueError("Unsafe pinned experiment registration")
        entry["path"] = directory
    return result


def verify_pinned(directory):
    """Validate hashes and safe regular files before exposing a generated case."""
    directory = Path(directory)
    integrity = directory.parent / "integrity.json"
    if not integrity.is_file() or integrity.resolve() != integrity.absolute():
        raise ValueError(
            "Pinned paint-drop assets missing; restore or regenerate this registered experiment"
        )
    records = json.loads(integrity.read_text())
    case = directory.name
    if not isinstance(records, dict) or f"{case}/manifest.json" not in records:
        raise ValueError("Pinned manifest is not hash-registered")
    for name, digest in records.items():
        path = directory.parent / name
        if (
            Path(name).is_absolute()
            or ".." in Path(name).parts
            or path.resolve() != path.absolute()
            or not path.is_file()
            or checksum(path) != digest
        ):
            raise ValueError(
                "Pinned experiment integrity failed; preserve products for investigation"
            )
    return records


def group_pinned(root, entries):
    """Group catalogue presentation without changing protected asset registrations."""
    config = Path(root) / "configs/pinned_experiments.toml"
    collections = (
        tomllib.loads(config.read_text()).get("collections", {})
        if config.is_file()
        else {}
    )
    by_id = {entry["id"]: entry for entry in entries}
    used = set()
    groups = []
    for key, collection in collections.items():
        datasets = collection.get("datasets", {})
        if (
            not re.fullmatch(r"[a-z][a-z0-9_]*", key)
            or key in by_id
            or not collection.get("name", "").strip()
            or not datasets
            or any(
                child not in by_id or child in used or not name.strip()
                for child, name in datasets.items()
            )
        ):
            raise ValueError("Invalid pinned collection registration")
        groups.append(
            {
                "id": key,
                "name": collection["name"],
                "kind": "paint-drop-collection",
                "pinned": True,
                "datasets": [
                    {**by_id[child], "name": name} for child, name in datasets.items()
                ],
            }
        )
        used.update(datasets)
    return groups + [entry for entry in entries if entry["id"] not in used]
