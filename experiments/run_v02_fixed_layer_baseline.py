"""V02 checkpoint and read-only stopped-run reporting; never bypass the gate."""

import argparse

from ssta_model.analysis.fixed_layer_baseline import inspect, seal, verify
from ssta_model.fixed_layer_baseline import develop
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["run", "report", "seal", "verify"])
    args = parser.parse_args()
    print(
        {"run": develop, "report": inspect, "seal": seal, "verify": verify}[
            args.action
        ](project_root())
    )
