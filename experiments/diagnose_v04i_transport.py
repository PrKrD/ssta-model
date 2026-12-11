"""Offline regional geostrophic heat-transport diagnosis; no ocean integration."""

import argparse

from ssta_model import anomalous_geostrophic_transport as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "run",
            "figures",
            "supplement",
            "comparison_structure",
            "gradient_budget_sensitivity",
            "finalise_units_and_support",
            "verify",
        ],
    )
    a = p.parse_args()
    print(getattr(experiment, a.action)(project_root()))
