"""Read-only sizes and exact duplicate checks; deliberately no deletion operation."""

import hashlib
import json
import re
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path


def inventory(root, destination):
    root = Path(root)
    runs = root / "runs"
    if Path(destination).exists():
        raise FileExistsError(destination)
    references = defaultdict(set)
    for doc in (root / "docs").glob("*.md"):
        for match in re.finditer(r"runs/([A-Za-z0-9_-]+)", doc.read_text()):
            references[match.group(1)].add(str(doc.relative_to(root)))
    folders = []
    for folder in sorted(runs.iterdir()):
        if not folder.is_dir():
            continue
        files = [f for f in folder.rglob("*") if f.is_file() and not f.is_symlink()]
        folders.append(
            {
                "folder": str(folder.relative_to(root)),
                "files": len(files),
                "bytes": sum(f.stat().st_size for f in files),
                "allocated_bytes": sum(f.stat().st_blocks * 512 for f in files),
                "reports": sorted(references[folder.name]),
            }
        )
    # Restrict content hashing to relevant scientific pilot products; browser
    # profiles are inventoried by size only, without reading personal/cache data.
    candidates = []
    for name in [
        "advection_scheme_comparison",
        "advection_scheme_comparison_development",
        "advection_MC_benchmarks",
        "global_muscl_advection_pilot_preflight",
    ]:
        candidates.extend(
            f for f in (runs / name).rglob("*") if f.is_file() and not f.is_symlink()
        )
    candidates.extend(
        (runs / "global_muscl_advection_pilot/B").glob("*advection_coverage.nc")
    )
    by_size = defaultdict(list)
    for f in candidates:
        if f.stat().st_size:
            by_size[f.stat().st_size].append(f)
    duplicates = []
    for size, files in by_size.items():
        if len(files) < 2:
            continue
        by_hash = defaultdict(list)
        for f in files:
            h = hashlib.sha256()
            with f.open("rb") as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    h.update(block)
            by_hash[h.hexdigest()].append(f)
        for digest, group in by_hash.items():
            if len(group) < 2:
                continue

            def priority(f):
                name = str(f)
                return (
                    0
                    if "/validated/" in name
                    or "/global_muscl_advection_pilot/B/" in name
                    else 1,
                    name,
                )

            group.sort(key=priority)
            duplicates.append(
                {
                    "sha256": digest,
                    "bytes_each": size,
                    "canonical": str(group[0].relative_to(root)),
                    "copies": [str(f.relative_to(root)) for f in group[1:]],
                    "redundant_bytes": size * (len(group) - 1),
                }
            )
    disposable = []
    for name in [
        "chrome-profile",
        "matrix-profile",
        "test-profile",
        "browser-tools/node_modules",
    ]:
        folder = runs / "frontend_layout" / name
        files = [f for f in folder.rglob("*") if f.is_file() and not f.is_symlink()]
        disposable.append(
            {
                "folder": str(folder.relative_to(root)),
                "bytes": sum(f.stat().st_size for f in files),
                "classification": "Disposable browser/tool cache candidate; not a proven byte-identical directory. Retain screenshots and JSON; check no running browser uses profile before any later cleanup.",
            }
        )
    result = {
        "utc": datetime.now(UTC).isoformat(),
        "folders": folders,
        "pilot_exact_duplicate_groups": duplicates,
        "pilot_redundant_bytes": sum(d["redundant_bytes"] for d in duplicates),
        "browser_cache_candidates": disposable,
        "browser_cache_candidate_bytes": sum(d["bytes"] for d in disposable),
        "deletions": [],
        "qualification": "Apparent/stat-block bytes are estimates; APFS clones/snapshots and links can change physical space reclaimed. Duplicate paths may still be referenced by provenance: review canonical-reference changes before removal.",
    }
    Path(destination).write_text(json.dumps(result, indent=2) + "\n")
    return result
