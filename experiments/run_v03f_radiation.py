"""Opt-in radiation preparation, compact figures and read-only verification."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.radiative_forcing import prepare, process

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=["prepare", "offline", "recover", "figures", "finalize", "verify"],
    )
    p.add_argument("--prior-log", type=Path)
    a = p.parse_args()
    root = project_root()
    if a.action == "prepare":
        result = prepare(root, a.prior_log)
    elif a.action == "offline":
        result = process(root)
    elif a.action == "recover":
        from ssta_model.analysis.radiative_recovery import recover

        result = recover(root, a.prior_log)
    else:
        from ssta_model.analysis.radiative_publication import figures, finalize, verify

        result = {"figures": figures, "finalize": finalize, "verify": verify}[a.action](
            root
        )
    print(result)
