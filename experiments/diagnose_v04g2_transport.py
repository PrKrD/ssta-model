"""V04-G2 bounded offline representativeness; never advance an ocean state."""

import argparse

from ssta_model import transport_representativeness as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "observed",
            "perfect_model",
            "hydrography",
            "context_comparison",
            "native_information_loss",
            "figures",
            "verify",
        ],
    )
    args = p.parse_args()
    print(getattr(experiment, args.action)(project_root()))
