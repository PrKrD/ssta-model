"""Offline observed fixed-layer residuals; no integration entry point."""

import argparse

from ssta_model import observed_budget_diagnosis as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "mapping",
            "sources",
            "analyze",
            "supplement",
            "structure",
            "figures",
            "verify",
        ],
    )
    args = p.parse_args()
    print(getattr(experiment, args.action)(project_root()))
