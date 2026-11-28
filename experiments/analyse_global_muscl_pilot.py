"""Analyse completed monthly global-grid pilot outputs without model execution."""

import argparse
from pathlib import Path

from ssta_model.analysis.global_advection_diagnostics import analyse

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--folder", type=Path, default=Path("runs/global_muscl_advection_pilot")
    )
    analyse(parser.parse_args().folder)
