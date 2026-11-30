"""Verify partner means without executing their scripts or modifying inputs."""

import argparse
from pathlib import Path

from ssta_model.analysis.mean_stress_verification import verify
from ssta_model.paths import project_root, resolve_path

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--old-source", type=Path, required=True)
    p.add_argument("--new-source", type=Path, required=True)
    p.add_argument(
        "--output", type=Path, default=Path("runs/era5_mean_stress_verification")
    )
    args = p.parse_args()
    if not args.output.resolve().is_relative_to(Path("runs").resolve()):
        p.error("Output must stay under ignored runs/")
    verify(
        resolve_path(project_root(), args.old_source),
        resolve_path(project_root(), args.new_source),
        args.output,
    )
