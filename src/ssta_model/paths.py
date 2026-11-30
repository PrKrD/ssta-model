"""Canonical local locations; no scientific files are moved or created here.

SSTA_DATA_ROOT optionally replaces the repository's data/ directory. Explicit
absolute paths stay explicit. Results, pinned packages and API URLs stay local
to the project, outside the data override and its disposal policy.
"""

import os
from pathlib import Path


def project_root(root=None):
    return (
        Path(root).resolve()
        if root is not None
        else Path(__file__).resolve().parents[2]
    )


def data_root(root=None):
    override = os.environ.get("SSTA_DATA_ROOT")
    if override:
        path = Path(override).expanduser()
        if not path.is_absolute():
            raise ValueError("SSTA_DATA_ROOT must be an absolute data-directory path")
        return path.resolve()
    return project_root(root) / "data"


def resolve_path(root, path):
    """Resolve current access only; never rewrite a historical source record."""
    path = Path(path)
    if path.is_absolute():
        return path.resolve()
    if ".." in path.parts:
        raise ValueError("Repository-relative paths cannot contain '..'")
    if path.parts and path.parts[0] == "data":
        return data_root(root).joinpath(*path.parts[1:])
    return project_root(root) / path


def source_key(root, path):
    """Stable logical input key, including when data live outside the checkout."""
    path = Path(path).resolve()
    data = data_root(root)
    if path.is_relative_to(data):
        return (Path("data") / path.relative_to(data)).as_posix()
    return path.relative_to(project_root(root)).as_posix()


def processed_root(root=None):
    return data_root(root) / "processed"


def cache_root(root=None):
    return project_root(root) / "runs/application_cache"


def pinned_root(root=None):
    return project_root(root) / "runs/pinned_experiments"


def interactive_root(root=None):
    return project_root(root) / "runs/interactive_damping"


def validation_root(root=None):
    """Existing named validation packages remain directly under runs/."""
    return project_root(root) / "runs"
