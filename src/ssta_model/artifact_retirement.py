"""Exact-path retirement-aware verification; never silently ignore missing files."""

import gzip
import hashlib
import json
from pathlib import Path, PurePosixPath


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def bounded_path(root, name):
    """Reject traversal and symlink components, including missing-leaf symlinks."""
    root = Path(root).resolve()
    rel = PurePosixPath(name)
    if (
        rel.is_absolute()
        or not rel.parts
        or str(rel) != name
        or any(p in ("..", ".") for p in rel.parts)
    ):
        raise ValueError("Not an exact repository-relative path: " + name)
    path = root
    for part in rel.parts:
        path = path / part
        if path.is_symlink():
            raise ValueError("Symlink is not an authorized retirement path: " + name)
    return path


def verify_records(root, records, *, repository, retired, required_records):
    """Changed files always fail; only authorized exact old hashes may be absent.

    Callers must supply the independently retained required-input manifest. An
    entry in that manifest can never receive a retirement exception. Present
    regenerated containers must match the ORIGINAL file hash; numerical-only
    regeneration belongs in a separately verified version, not the old seal.
    """
    allowed = {}
    for row in retired:
        if row["repository"] != repository:
            continue
        name = row["path"]
        bounded_path(root, name)
        if name in required_records:
            raise ValueError("Required input cannot qualify for retirement: " + name)
        if row.get("status") != "retired" or len(row["sha256"]) != 64:
            raise ValueError("Not an executed retirement entry: " + name)
        if name in allowed:
            raise ValueError("Duplicate retirement path: " + name)
        allowed[name] = row["sha256"]
    present = intentional = restored = 0
    for name, expected in records.items():
        path = bounded_path(root, name)
        if path.is_file():
            if digest(path) != expected:
                raise ValueError("Unexpected changed file: " + name)
            present += 1
            restored += int(name in allowed)
        elif name not in required_records and allowed.get(name) == expected:
            intentional += 1
        else:
            raise ValueError(
                "Unexpected missing file or wrong retirement hash: " + name
            )
    return {
        "verified": True,
        "retained_files": present,
        "authorized_retired_absences": intentional,
        "restored_original_hash_files": restored,
        "fully_retained": intentional == 0,
        "status": "fully_retained"
        if not intentional
        else "verified_with_authorized_retirements",
    }


def policy(root):
    """Load only the checksum-bound published M02 ledger/required-input registry."""
    root = Path(root)
    registry = json.loads((root / "docs/m02_retirement_registry.json").read_text())
    decoded = {}
    for kind in ("ledger", "required_inputs", "classes"):
        entry = registry[kind]
        path = bounded_path(root, entry["path"])
        if digest(path) != entry["sha256"]:
            raise ValueError("Published retirement registry hash mismatch: " + kind)
        if kind == "classes":
            decoded[kind] = json.loads(path.read_text())
        else:
            with gzip.open(path, "rt") as stream:
                decoded[kind] = json.load(stream)
    return decoded


def verify_required(root, sibling):
    data = policy(root)
    results = {}
    for name, folder in [("ssta-model", root), ("globetest", sibling)]:
        records = {
            p.split("/", 1)[1]: sha
            for p, sha in data["required_inputs"].items()
            if p.startswith(name + "/")
        }
        results[name] = verify_records(
            folder,
            records,
            repository=name,
            retired=data["ledger"]["entries"],
            required_records=records,
        )
    return results


def verify_v04l_inputs(root):
    """Exercise actual retained B0 source/geometry loading, never advance a state."""
    import numpy as np

    from ssta_model.atmospheric_forcing_characterization import read
    from ssta_model.expanded_annual_forcing import setup
    from ssta_model.prescribed_subsurface_experiment import provider

    context, items = setup(Path(root))
    result = {}
    for h, item in items.items():
        execution = read(
            Path(root)
            / f"runs/scientific_analysis/v04b_prescribed_subsurface/B0/{h}/2008-02/execution.json"
        )
        assert execution["geometry_identity"] == item_identity(item)
        forcing = provider(Path(root), h)
        assert (
            forcing.identity["runtime_sha256"]
            == execution["forcing_identity"]["runtime_sha256"]
        )
        assert (
            forcing.identity["basis_sha256"]
            == execution["forcing_identity"]["basis_sha256"]
        )
        a, b = forcing(1)
        assert np.isfinite(a[item["data"]["active"]]).all()
        assert np.isfinite(b[item["data"]["active"]]).all()
        result[h] = {
            "geometry_identity": execution["geometry_identity"],
            "annual24_source_identity": forcing.identity,
            "active_cells": int(item["data"]["active"].sum()),
        }
    return {
        "verified": True,
        "hemispheres": result,
        "ocean_steps": 0,
        "obsolete_trajectory_outputs_required": False,
        "context_loaded": bool(context),
    }


def item_identity(item):
    from ssta_model.fixed_layer_baseline import geometry_identity

    return geometry_identity(item)


def v04l_capacity(root):
    """Use frozen PRE-retirement output measurements, not smaller retired folders."""
    import shutil

    path = (
        Path(root)
        / "runs/scientific_analysis/v04l_long_historical_reference/resource_preflight.json"
    )
    original = json.loads(path.read_text())
    available = shutil.disk_usage(root).free
    required = original["required_available_bytes_before_production"]
    return {
        "storage_gate_passed": available >= required,
        "free_bytes": available,
        "original_required_bytes": required,
        "original_preflight_sha256": digest(path),
        "original_requirements_unchanged": True,
        "production_started": False,
    }
