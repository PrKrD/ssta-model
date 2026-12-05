"""One bounded offline formulation study; no dynamical action exists."""

import argparse
from pathlib import Path

from ssta_model.paths import project_root
from ssta_model.subsurface_memory_assessment import prepare, process

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action", choices=["prepare", "process", "figures", "finalize", "verify"]
    )
    p.add_argument("--prior-log", type=Path)
    a = p.parse_args()
    root = project_root()
    if a.action == "prepare":
        result = prepare(root, a.prior_log)
    elif a.action == "process":
        result = process(root)
    else:
        from ssta_model.analysis.subsurface_memory_publication import (
            figures,
            finalize,
            verify,
        )

        result = {"figures": figures, "finalize": finalize, "verify": verify}[a.action](
            root
        )
    print(result)
