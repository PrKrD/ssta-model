"""Read completed monthly fields and compare matched coupling-policy responses."""

import argparse
from pathlib import Path

from ssta_model.analysis.timestep_comparison import compare_policies

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--folder", type=Path, default=Path("runs/global_advection_timestep_review")
    )
    compare_policies(parser.parse_args().folder)
