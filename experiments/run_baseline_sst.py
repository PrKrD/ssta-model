"""Create the approved protected five-year notes-aligned baseline, without overwrites."""

import argparse
from pathlib import Path

from ssta_model.baseline_sst import DESTINATION, preflight, run, verify_baseline

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--preflight", action="store_true")
    action.add_argument("--run", action="store_true")
    action.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if args.preflight:
        preflight(root)
    elif args.run:
        run(root)
    else:
        print(verify_baseline(root / DESTINATION))
