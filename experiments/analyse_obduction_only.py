"""Read-only monthly comparison and figures for one completed obduction run."""

import argparse
from pathlib import Path

from ssta_model.analysis.obduction_validation import compare_run

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    args = parser.parse_args()
    compare_run(Path(__file__).resolve().parents[1], args.run_id)
