"""Launch only the tracked two-year, three-case global-grid experiment."""

import argparse
from pathlib import Path

from ssta_model.analysis.global_advection import launch

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config", type=Path, default=Path("configs/global_muscl_advection_pilot.toml")
    )
    launch(parser.parse_args().config)
