"""Read-only local inode inventory. First sorted path owns shared bytes."""

import os
from collections import defaultdict
from pathlib import Path
from statistics import median

from e05_work import mark, measure


def group(f):
    p = f.parts
    if p[0] == "data":
        return "/".join(p[:2])
    if p[0] != "runs":
        return p[0]
    if p[1] == "application_cache" or "cache" in p:
        return "caches"
    if p[1].startswith("e04"):
        return "E04 evidence"
    if p[1].startswith("a") and p[1][1:2].isdigit():
        return "A studies"
    return "other runs"


def inventory():
    seen = set()
    sizes = defaultdict(list)
    allocated = defaultdict(int)
    links = aliases = 0
    for root, dirs, files in os.walk(".", onerror=lambda e: (_ for _ in ()).throw(e)):
        dirs.sort()
        if root == "./runs" and "e05" in dirs:
            dirs.remove("e05")
        links += sum((Path(root) / k).is_symlink() for k in dirs)
        for k in sorted(files):
            f = Path(root) / k
            if f.is_symlink():
                links += 1
                continue
            stat = f.stat()
            key = stat.st_dev, stat.st_ino
            if key in seen:
                aliases += 1
                continue
            seen.add(key)
            for tag in (
                "all",
                "group:" + group(f),
                "extension:" + f.suffix.lower(),
                "family:" + "/".join(f.parts[:2]) if len(f.parts) > 2 else "top",
            ):
                allocated[tag] += stat.st_blocks * 512
                sizes[tag].append(stat.st_size)
    return dict(
        symlinks=links,
        hardlink_aliases=aliases,
        rows={
            k: [len(v), sum(v), allocated[k], median(v), max(v)]
            for k, v in sizes.items()
        },
    )


if __name__ == "__main__":
    r = measure(
        "inventory",
        "inventory",
        inventory,
        "local snapshot excluding runs/e05",
        __file__,
    )
    for prefix in ("all", "group:", "extension:", "family:"):
        print(
            sorted(
                ((v[1], k) for k, v in r["rows"].items() if k.startswith(prefix)),
                reverse=True,
            )[:14]
        )
    mark("inventory", "verified")
