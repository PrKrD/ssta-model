"""Verify partner means without executing their scripts or modifying inputs."""

import argparse
from pathlib import Path

from ssta_model.analysis.mean_stress_verification import verify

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
    verify(args.old_source, args.new_source, args.output)
