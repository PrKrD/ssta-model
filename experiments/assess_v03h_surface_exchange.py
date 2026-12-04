"""One offline V03-H assessment; no ocean integration action exists."""

import argparse
from pathlib import Path

from ssta_model.effective_surface_exchange import prepare, process
from ssta_model.paths import project_root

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
        from ssta_model.analysis.effective_surface_publication import (
            figures,
            finalize,
            verify,
        )

        result = {"figures": figures, "finalize": finalize, "verify": verify}[a.action](
            root
        )
    print(result)
