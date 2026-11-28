"""Inspect the saved EOF stress products without fitting or changing inputs."""

import argparse
from pathlib import Path

from ssta_model.analysis.eof_wind_stress import investigate

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old-repository", required=True, type=Path)
    parser.add_argument(
        "--output", type=Path, default=Path("runs/eof_wind_stress_investigation")
    )
    args = parser.parse_args()
    if not args.output.resolve().is_relative_to(Path("runs").resolve()):
        parser.error("Diagnostic output must stay inside ignored runs/")
    investigate(args.old_repository, args.output)
