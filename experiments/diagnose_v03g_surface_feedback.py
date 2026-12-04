"""Bounded V03-G offline diagnostics; no integration action exists."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.surface_feedback_diagnosis import (
    audit_feedback,
    forcing,
    observations,
    prepare,
)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "prepare",
            "audit",
            "forcing",
            "observations",
            "figures",
            "finalize",
            "verify",
        ],
    )
    p.add_argument("--prior-log", type=Path)
    a = p.parse_args()
    root = project_root()
    if a.action == "prepare":
        result = prepare(root, a.prior_log)
    elif a.action in ["audit", "forcing", "observations"]:
        result = {
            "audit": audit_feedback,
            "forcing": forcing,
            "observations": observations,
        }[a.action](root)
    else:
        from ssta_model.analysis.surface_feedback_publication import (
            figures,
            finalize,
            verify,
        )

        result = {"figures": figures, "finalize": finalize, "verify": verify}[a.action](
            root
        )
    print(result)
