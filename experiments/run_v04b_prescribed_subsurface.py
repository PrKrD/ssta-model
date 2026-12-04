"""Run only the controlled V04-B reference/prescribed-source comparison."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.prescribed_subsurface_experiment import materialize, prepare, production

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "materialize",
            "production",
            "analyze",
            "audit",
            "finalize",
            "verify",
        ],
    )
    p.add_argument("--prior-log", type=Path)
    args = p.parse_args()
    root = project_root()
    if args.action == "prepare":
        result = prepare(root, args.prior_log)
    elif args.action in ["materialize", "production"]:
        result = {"materialize": materialize, "production": production}[args.action](
            root
        )
    else:
        from ssta_model.analysis.prescribed_subsurface_response import (
            analyze,
            audit,
            finalize,
            verify,
        )

        result = {
            "analyze": analyze,
            "audit": audit,
            "finalize": finalize,
            "verify": verify,
        }[args.action](root)
    print(result)
