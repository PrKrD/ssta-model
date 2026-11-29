"""Auditable, bounded retirement of generated experiments; never scientific inputs."""

import hashlib
import json
import shutil
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def inventory(root, paths):
    root = Path(root).resolve()
    result = []
    for relative in paths:
        folder = root / relative
        files = []
        for p in sorted(folder.rglob("*")):
            if p.is_symlink():
                files.append(
                    {
                        "path": str(p.relative_to(root)),
                        "bytes": p.lstat().st_size,
                        "symlink": str(p.readlink()),
                    }
                )
                continue
            if p.is_file():
                files.append(
                    {"path": str(p.relative_to(root)), "bytes": p.stat().st_size}
                )
        result.append(
            {"path": relative, "bytes": sum(f["bytes"] for f in files), "files": files}
        )
    return result


def archive(root, entries, destination):
    """Preserve compact evidence, including metadata-only display manifests."""
    root, destination = Path(root), Path(destination)
    result = []
    for entry in entries:
        for item in entry["files"]:
            p = root / item["path"]
            if "symlink" in item:
                continue
            if any(
                x in p.parts
                for x in (
                    "node_modules",
                    "browser-profile",
                    "browser-profile-125",
                    "browser-profile-150",
                )
            ):
                continue
            if any(
                "profile" in x and x != "profile.txt" for x in p.parts
            ) and p.suffix not in (".json", ".png"):
                continue
            if (
                p.suffix.lower()
                not in (".json", ".csv", ".png", ".svg", ".toml", ".txt", ".log", ".md")
                or item["bytes"] > 3_000_000
            ):
                continue
            # Cache manifests are retained as provenance, never cache arrays.
            target = destination / item["path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, target)
            if target.stat().st_size != item["bytes"] or digest(target) != digest(p):
                raise ValueError(f"Archive verification failed: {p}")
            result.append(
                {**item, "archive": str(target.relative_to(root)), "sha256": digest(p)}
            )
    return result


def retire(root, entries, archive_records):
    """Delete exactly inventoried regular files; refuse mutation or any symlink.

    All parent paths must be runs/<one folder> or the obsolete display directory.
    A changed inventory aborts before the first removal. Evidence is checked first.
    """
    root = Path(root).resolve()
    for item in archive_records:
        p = root / item["archive"]
        if p.stat().st_size != item["bytes"] or digest(p) != item["sha256"]:
            raise ValueError("Archived evidence is missing or changed")
    for entry in entries:
        relative = Path(entry["path"])
        if not (
            (len(relative.parts) == 2 and relative.parts[0] == "runs")
            or str(relative) == "frontend/public/data/era5_comparison"
        ):
            raise ValueError(f"Outside generated-output boundary: {relative}")
        p = root / relative
        if p.is_symlink() or p.resolve() != p.absolute():
            raise ValueError("Refusing linked retirement path")
        if inventory(root, [str(relative)])[0] != entry:
            raise ValueError(f"Candidate changed after inventory: {relative}")
    recovered = 0
    for entry in entries:
        shutil.rmtree(root / entry["path"])
        recovered += entry["bytes"]
    return recovered


def write_json(path, content):
    Path(path).write_text(json.dumps(content, indent=2) + "\n")
