"""Run only the explicitly configured two-year regional scheme comparison."""

import argparse
from pathlib import Path

from ssta_model.analysis.advection_comparison import compare

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--config", type=Path, default=Path("configs/advection_scheme_pilot.toml")
    )
    p.add_argument(
        "--output", type=Path, default=Path("runs/advection_scheme_comparison")
    )
    a = p.parse_args()
    if not a.output.resolve().is_relative_to(Path("runs").resolve()):
        p.error("Outputs must stay under ignored runs/")
    compare(a.output, a.config)
