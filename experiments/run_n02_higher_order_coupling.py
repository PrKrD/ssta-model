"""Run an explicitly gated, bounded N02 stage; no full historical integrations."""

import argparse

from ssta_model.higher_order_coupling import (
    benchmark,
    control,
    controlled,
    gate,
    higher_reference,
    monitor,
    prepare,
    reference,
    refine,
    screen,
    stiffness,
    verify,
)
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=[
            "prepare",
            "gate",
            "screen",
            "reference",
            "refine",
            "controlled",
            "stiffness",
            "control",
            "benchmark",
            "higher-reference",
            "verify",
            "final-gate",
            "monitor",
        ],
    )
    args = parser.parse_args()
    result = {
        "prepare": prepare,
        "gate": gate,
        "screen": screen,
        "reference": reference,
        "refine": refine,
        "controlled": controlled,
        "stiffness": stiffness,
        "control": control,
        "benchmark": benchmark,
        "higher-reference": higher_reference,
        "verify": verify,
        "final-gate": lambda root: gate(root, final=True),
        "monitor": monitor,
    }[args.action](project_root())
    if args.action == "verify":
        print(result)
