"""Bounded offline V03-E diagnosis; no model integration action exists."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.transport_boundary_diagnosis import analyze, finalize, prepare, verify

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["prepare", "analyze", "finalize", "verify"])
    p.add_argument("--prior-log", type=Path)
    a = p.parse_args()
    root = project_root()
    print(
        prepare(root, a.prior_log)
        if a.action == "prepare"
        else {"analyze": analyze, "finalize": finalize, "verify": verify}[a.action](
            root
        )
    )
