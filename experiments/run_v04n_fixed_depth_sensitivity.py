"""Run the qualified fixed winter depth sensitivity in its declared stages."""

import argparse
from pathlib import Path

from ssta_model.fixed_depth_sensitivity import run

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "production"))
    run(Path.cwd(), parser.parse_args().stage)
