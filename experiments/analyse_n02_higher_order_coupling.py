"""Assess completed N02 screening without advancing any model."""

import argparse

from ssta_model.analysis.higher_order_assessment import refined_assessment
from ssta_model.analysis.higher_order_coupling import screen_assessment
from ssta_model.analysis.higher_order_results import finish
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["screen", "refined", "finish"], default="screen", nargs="?"
    )
    args = parser.parse_args()
    {"screen": screen_assessment, "refined": refined_assessment, "finish": finish}[
        args.action
    ](project_root())
