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


# Current-location aliases only; saved scientific provenance is never rewritten.
DATA_RELOCATIONS = {
    "external/mslp_wind_stress_regression": "raw/atmosphere/mslp_wind_stress_regression",
    "temp": "raw/partner_circulation",
}


def _current_data_path(relative):
    for previous, current in DATA_RELOCATIONS.items():
        old = Path(previous)
        if relative.is_relative_to(old):
            return Path(current) / relative.relative_to(old)
    return relative


def raw_root(root=None):
    return data_root(root) / "raw"


def partner_root(root=None):
    return raw_root(root) / "partner_circulation"


def stress_regression_root(root=None):
    return raw_root(root) / "atmosphere/mslp_wind_stress_regression"


def resolve_path(root, path):
    """Resolve current access only; never rewrite a historical source record."""
    path = Path(path)
    if path.is_absolute():
        # Recognise recorded paths within this checkout or the configured data root.
        # Other explicit absolute source paths retain their original meaning.
        for base in (project_root(root) / "data", data_root(root)):
            if path.is_relative_to(base):
                relative = path.relative_to(base)
                relocated = _current_data_path(relative)
                if relocated != relative:
                    return data_root(root) / relocated
        return path.resolve()
    if ".." in path.parts:
        raise ValueError("Repository-relative paths cannot contain '..'")
    if path.parts and path.parts[0] == "data":
        return data_root(root) / _current_data_path(Path(*path.parts[1:]))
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
