"""Offline CNES-CLS22 assessment; no simulation or production-input selection."""

import argparse

from ssta_model.modern_circulation import assess, completion, figures, prepare, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["prepare", "assess", "figures", "completion", "verify"]
    )
    action = parser.parse_args().action
    print(
        {
            "prepare": prepare,
            "assess": assess,
            "figures": figures,
            "completion": completion,
            "verify": verify,
        }[action](project_root())
    )
