"""Read-only, bounded duplicate screening within explicitly supplied roots."""

import hashlib
import os
from collections import defaultdict
from pathlib import Path
from time import perf_counter

from ssta_model.data.prepare import checksum


def category(name):
    p = Path(name)
    parts = p.parts
    if ".git" in parts:
        return "git"
    if "node_modules" in parts:
        return "node_dependencies"
    if ".venv" in parts or "venv" in parts:
        return "python_environment"
    if any(
        v in parts for v in [".cache", ".pytest_cache", ".ruff_cache", "__pycache__"]
    ):
        return "package_and_tool_caches"
    if "dist" in parts or "build" in parts:
        return "build_outputs"
    if p.name == "stage_states.nc":
        return "detailed_internal_stage_states"
    if len(parts) > 1 and parts[:2] == ("data", "raw"):
        return "raw_data"
    if len(parts) > 1 and parts[:2] == ("data", "processed"):
        return "processed_data"
    if "scientific_analysis" in parts or "pinned_experiments" in parts:
        return "protected_scientific_and_pinned_products"
    if "interactive" in name or "preview_runs" in name:
        return "disposable_preview_candidates"
    if "application_cache" in parts:
        return "application_cache"
    if "public" in parts and "data" in parts:
        return "generated_viewer_assets"
    return "other_including_unclassified_runs"


def digest(path, edge_only=False):
    if not edge_only:
        return checksum(Path(path))
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        if edge_only:
            h.update(stream.read(65536))
            stream.seek(max(0, Path(path).stat().st_size - 65536))
            h.update(stream.read(65536))
        else:
            for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
                h.update(block)
    return h.hexdigest()


def inventory(roots, minimum_duplicate_bytes=1024 * 1024):
    """No symlink traversal, mutation, cleanup recommendations or outside search."""
    started = perf_counter()
    reports, sizes = {}, defaultdict(list)
    for root in map(Path, roots):
        if not root.is_dir():
            reports[str(root)] = {"accessible": False}
            continue
        total = [0, 0]
        top, classes = defaultdict(lambda: [0, 0]), defaultdict(lambda: [0, 0])
        largest, errors = [], []
        count = 0
        for directory, dirs, files in os.walk(
            root, followlinks=False, onerror=lambda e: errors.append(str(e))
        ):
            for name in files + dirs:
                path = Path(directory) / name
                try:
                    s = path.lstat()
                except OSError as e:
                    errors.append(str(e))
                    continue
                # Directory allocation contributes to totals but not file duplication.
                relative = path.relative_to(root)
                amount = [s.st_size, s.st_blocks * 512]
                for j in [0, 1]:
                    total[j] += amount[j]
                    top[relative.parts[0]][j] += amount[j]
                    classes[category(str(relative))][j] += amount[j]
                if path.is_file() and not path.is_symlink():
                    count += 1
                    largest.append((s.st_size, s.st_blocks * 512, str(relative)))
                    if s.st_size >= minimum_duplicate_bytes:
                        sizes[s.st_size].append(str(path))
        reports[str(root)] = {
            "accessible": True,
            "apparent_bytes": total[0],
            "allocated_bytes": total[1],
            "regular_files": count,
            "top_level_directories_and_files": dict(
                sorted(top.items(), key=lambda x: -x[1][0])
            ),
            "categories_apparent_allocated_bytes": dict(classes),
            "largest_files": [
                {"path": p, "apparent_bytes": a, "allocated_bytes": b}
                for a, b, p in sorted(largest, reverse=True)[:25]
            ],
            "read_errors": errors,
        }
    duplicates = []
    screened = 0
    for size, paths in sizes.items():
        if len(paths) < 2:
            continue
        edges = defaultdict(list)
        for p in paths:
            edges[digest(p, True)].append(p)
            screened += 1
        for group in edges.values():
            if len(group) < 2:
                continue
            full = defaultdict(list)
            for p in group:
                full[digest(p)].append(p)
            for sha, identical in full.items():
                if len(identical) > 1:
                    duplicates.append(
                        {"bytes_each": size, "sha256": sha, "paths": identical}
                    )
    return {
        "roots": reports,
        "byte_identical_duplicate_groups": sorted(
            duplicates, key=lambda x: -x["bytes_each"]
        ),
        "duplicate_screen": {
            "minimum_bytes": minimum_duplicate_bytes,
            "files_edge_screened": screened,
            "method": "equal length, first and last 64KiB, then full SHA256 for matching groups; no symlink traversal",
        },
        "notes": [
            "Allocated bytes use st_blocks*512; APFS shared extents cannot be distinguished and may be counted more than once.",
            "Apparent total includes directory entries and symlink lengths; no traversal through symlink destinations.",
            "Category classification is by existing path/name, not authority to delete. Detailed stages are separated from parent scientific totals.",
            "Byte identity does not establish disposability or remove independent provenance/runtime dependencies.",
            "No files deleted, relocated or compressed. No search outside the two requested roots.",
        ],
        "runtime_seconds": perf_counter() - started,
    }


def directory_breakdown(roots, depth=3):
    """Sizes of named subtrees, without interpreting unknown data provenance."""
    results = {}
    for root in map(Path, roots):
        sizes = defaultdict(lambda: [0, 0])
        for directory, dirs, files in os.walk(root, followlinks=False):
            for name in files + dirs:
                path = Path(directory) / name
                s = path.lstat()
                relative = path.relative_to(root)
                for n in range(1, min(depth, len(relative.parts)) + 1):
                    prefix = str(Path(*relative.parts[:n]))
                    sizes[prefix][0] += s.st_size
                    sizes[prefix][1] += s.st_blocks * 512
        results[str(root)] = dict(sorted(sizes.items(), key=lambda x: -x[1][0])[:45])
    return results
