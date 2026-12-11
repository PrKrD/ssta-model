"""Complete realized surface flux replay; no reference promotion."""

import argparse

from ssta_model import complete_flux_replay as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=["sources", "source_comparison", "production", "analyze", "verify"],
    )
    a = p.parse_args()
    print(getattr(experiment, a.action)(project_root()))
