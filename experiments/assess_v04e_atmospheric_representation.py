"""One bounded offline representation study; no integration or synthetic action."""

import argparse
from pathlib import Path

from ssta_model.atmospheric_representation import prepare, process
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "process",
            "recover-initial-preparation",
            "figures",
            "frequency-display",
            "finalize",
            "verify",
        ],
    )
    p.add_argument("--prior-log", type=Path)
    args = p.parse_args()
    root = project_root()
    if args.action == "prepare":
        result = prepare(root, args.prior_log)
    elif args.action == "process":
        result = process(root)
    elif args.action == "recover-initial-preparation":
        result = process(root, recover_initial_preparation=True)
    else:
        from ssta_model.analysis import (
            forcing_representation_diagnostics as diagnostics,
        )

        result = getattr(diagnostics, args.action.replace("-", "_"))(root)
    print(result)
