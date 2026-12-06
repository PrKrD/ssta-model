"""One historical F72 control and F0 trajectory; no later experiments."""

import argparse

from ssta_model import f72_historical_forcing as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=["prepare", "sources", "production", "analyze", "figures", "verify"],
    )
    args = parser.parse_args()
    print(getattr(experiment, args.action)(project_root()))
