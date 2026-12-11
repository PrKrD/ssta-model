"""Offline quantitative geostrophic shear/transport, never production circulation."""

import argparse

from ssta_model import depth_dependent_circulation as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "process",
            "heat_covariance",
            "divergence",
            "analyze",
            "figures",
            "verify",
        ],
    )
    args = p.parse_args()
    print(getattr(experiment, args.action)(project_root()))
