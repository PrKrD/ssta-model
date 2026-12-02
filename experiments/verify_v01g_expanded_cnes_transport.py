"""Explicit CNES/E3 February-only implementation verification."""

import argparse

from ssta_model.expanded_cnes_transport import (
    analyse,
    integrate,
    prepare,
    report,
    verify,
)
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action", choices=["prepare", "integrate", "analyse", "report", "verify"]
    )
    p.add_argument("--case", choices=["G2", "G3"])
    p.add_argument("--hemisphere", choices=["north", "south"])
    args = p.parse_args()
    if args.action == "integrate":
        print(integrate(project_root(), case=args.case, hemisphere=args.hemisphere))
    else:
        print(
            {
                "prepare": prepare,
                "analyse": analyse,
                "report": report,
                "verify": verify,
            }[args.action](project_root())
        )
