"""Read-only comparison of two completed mean/variable-Ekman API previews."""

import argparse

from ssta_model.analysis.time_varying_ekman import compare_runs
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mean-run", required=True)
    parser.add_argument("--variable-run", required=True)
    args = parser.parse_args()
    result = compare_runs(project_root(), args.mean_run, args.variable_run)
    print(result["global"]["C_minus_B"])
