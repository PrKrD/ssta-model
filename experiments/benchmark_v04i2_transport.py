"""Bounded offline source and native/footprint snapshot benchmark, no advance."""

import argparse

from ssta_model import anomalous_transport_benchmark as experiment
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "reproduce",
            "direct_gradients",
            "benchmark",
            "analyze",
            "exchange_comparison",
            "complete_metadata",
            "figures",
            "verify",
        ],
    )
    a = p.parse_args()
    print(getattr(experiment, a.action)(project_root()))
