"""Explicit bounded February V01-G3 actions."""

import argparse

from ssta_model.analysis.zero_initialized_policy import finish, seal
from ssta_model.paths import project_root
from ssta_model.zero_initialized_policy import own_control, principal, verify

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["principal", "own-control", "report", "seal", "verify"]
    )
    args = parser.parse_args()
    print(
        {
            "principal": principal,
            "own-control": own_control,
            "report": finish,
            "seal": seal,
            "verify": verify,
        }[args.action](project_root())
    )
