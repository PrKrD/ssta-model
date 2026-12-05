"""One original-ERA5 controlled sensitivity; never rerun B0/B1."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.unreconstructed_atmospheric_forcing import (
    materialize,
    prepare,
    production,
)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "materialize",
            "forcing_diagnostics",
            "production",
            "analyze",
            "audit",
            "figures",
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
        from ssta_model.analysis import unreconstructed_response

        result = getattr(unreconstructed_response, args.action)(root)
    print(result)
