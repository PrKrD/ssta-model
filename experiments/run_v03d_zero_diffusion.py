"""Explicitly selected V03-D zero-diffusion experiment; no reference reruns."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.zero_diffusion_experiment import prepare, production

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action", choices=["prepare", "production", "analyze", "finalize", "verify"]
    )
    p.add_argument("--prior-log", type=Path)
    a = p.parse_args()
    root = project_root()
    if a.action == "prepare":
        print(prepare(root, a.prior_log))
    elif a.action == "production":
        print(production(root))
    else:
        from ssta_model.analysis.zero_diffusion_response import (
            analyze,
            finalize,
            verify,
        )

        print(
            {"analyze": analyze, "finalize": finalize, "verify": verify}[a.action](root)
        )
