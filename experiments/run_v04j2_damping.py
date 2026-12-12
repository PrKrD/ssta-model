"""Run the bounded uniform positive damping sensitivity and offline diagnostics."""

import argparse

from ssta_model import damping_sensitivity
from ssta_model.analysis import damping_response
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "production",
            "diagnostics",
            "analyze",
            "physical_audit",
            "feasibility",
            "feedback_sensitivities",
            "frequency_curves",
            "figures",
            "verify",
        ],
        default="production",
        nargs="?",
    )
    action = p.parse_args().action
    module = (
        damping_sensitivity
        if action in ["production", "diagnostics"]
        else damping_response
    )
    print(getattr(module, action)(project_root()))
