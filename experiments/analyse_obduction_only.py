"""Read-only monthly comparison and figures for one completed obduction run."""

import argparse

from ssta_model.analysis.obduction_validation import compare_run
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    args = parser.parse_args()
    compare_run(project_root(), args.run_id)
