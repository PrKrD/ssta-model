"""Offline user-supplied DUACS assessment; no acquisition or production changes."""

import argparse

from ssta_model import coeval_surface_reference as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["prepare_monthly", "analyze", "figures", "verify"]
    )
    args = parser.parse_args()
    print(getattr(experiment, args.action)(project_root()))
