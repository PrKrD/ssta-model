"""Read-only comparison of two completed mean/variable-Ekman API previews."""

import argparse
from pathlib import Path

from ssta_model.analysis.time_varying_ekman import compare_runs

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mean-run", required=True)
    parser.add_argument("--variable-run", required=True)
    args = parser.parse_args()
    result = compare_runs(
        Path(__file__).resolve().parents[1], args.mean_run, args.variable_run
    )
    print(result["global"]["C_minus_B"])
