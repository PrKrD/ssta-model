"""Evaluate or read-only verify O02; never run the dynamical model."""

import argparse

from ssta_model.paths import project_root
from ssta_model.statistical_evaluation import compute, finalize, verify

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["compute", "finalize", "verify"])
    args = parser.parse_args()
    print(
        {"compute": compute, "finalize": finalize, "verify": verify}[args.action](
            project_root()
        )
    )
