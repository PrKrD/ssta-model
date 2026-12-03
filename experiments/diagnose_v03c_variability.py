"""Offline V03-C diagnosis; never run an ocean integration."""

import argparse

from ssta_model.paths import project_root
from ssta_model.temperature_variability_budget import analyze, finalize, verify

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["analyze", "finalize", "verify"])
    args = p.parse_args()
    print(
        {"analyze": analyze, "finalize": finalize, "verify": verify}[args.action](
            project_root()
        )
    )
