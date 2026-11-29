"""Run/reuse one controlled coupling policy and export its monthly outputs."""

import argparse
from pathlib import Path

from ssta_model.analysis.timestep_review import run_policy

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("configs/global_advection_timestep_review.toml"),
    )
    parser.add_argument("--days", type=int, choices=[7, 3], required=True)
    args = parser.parse_args()
    run_policy(args.config, args.days)
