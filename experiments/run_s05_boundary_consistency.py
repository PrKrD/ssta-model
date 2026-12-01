"""Verify corrected S05 sources or run the bounded numerical acceptance gate."""

import argparse

from ssta_model.boundary_consistency import preflight, prepare, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["sources", "preflight", "resume-preflight", "verify"]
    )
    args = parser.parse_args()
    if args.action == "resume-preflight":
        preflight(project_root(), resume=True)
    elif args.action == "verify":
        print(verify(project_root()))
    else:
        {"sources": prepare, "preflight": preflight}[args.action](project_root())
