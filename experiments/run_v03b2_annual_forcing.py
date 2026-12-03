"""Run only the explicitly selected annual24 forcing sensitivity."""

import argparse

from ssta_model.expanded_annual_forcing import materialize, production
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=["materialize", "production", "analyze", "audit", "finalize", "verify"],
    )
    args = p.parse_args()
    if args.action in ["audit", "finalize", "verify"]:
        from ssta_model.annual_forcing_verification import (
            finalize,
            verify,
            verify_science,
        )
        from ssta_model.expanded_annual_forcing import DESTINATION, save

        root = project_root()
        if args.action == "audit":
            result = verify_science(root)
            save(root / DESTINATION / "scientific_verification.json", result)
            print(
                {
                    "accepted_monthly_cases": result["accepted_monthly_cases"],
                    "four_accuracy_comparisons_pass": result[
                        "four_original_accuracy_comparisons_pass"
                    ],
                }
            )
        else:
            print({"finalize": finalize, "verify": verify}[args.action](root))
    elif args.action == "analyze":
        from ssta_model.analysis.expanded_annual_response import analyze

        print(analyze(project_root()))
    else:
        print(
            {"materialize": materialize, "production": production}[args.action](
                project_root()
            )
        )
