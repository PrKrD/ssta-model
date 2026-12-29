"""Exact local file identities. No data discovery or missing-file policy."""

import hashlib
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
