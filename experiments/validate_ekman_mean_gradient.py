"""Short preflight or read-only comparison of completed Task 2A previews."""

import argparse
from pathlib import Path

from ssta_model.analysis.ekman_mean_gradient import paired_comparison, preflight

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enabled", type=Path)
    parser.add_argument("--disabled", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if args.enabled is None and args.disabled is None:
        preflight(root)
    elif args.enabled is not None and args.disabled is not None:
        report = paired_comparison(root, args.enabled, args.disabled)
        print(report["global"])
    else:
        parser.error("Supply both run folders or neither (preflight)")
