"""Explicit expanded seasonal forcing preparation and read-only verification."""

import argparse

from ssta_model.expanded_seasonal_forcing import finalize, process, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["process", "finalize", "verify"])
    args = parser.parse_args()
    print(
        {"process": process, "finalize": finalize, "verify": verify}[args.action](
            project_root()
        )
    )
