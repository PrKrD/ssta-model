"""Preflight shared-face coupling, or compare two integrity-checked full previews."""

import argparse
from pathlib import Path

from ssta_model.analysis.combined_preview import compare, preflight
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--combined", type=Path)
    parser.add_argument("--advection", type=Path)
    args = parser.parse_args()
    root = project_root()
    if args.combined is None and args.advection is None:
        preflight(root)
    elif args.combined is not None and args.advection is not None:
        compare(root, args.combined, args.advection)
    else:
        parser.error("Supply both completed runs or neither for preflight")
