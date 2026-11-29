"""Run one cached February benchmark; never runs a historical record."""

import argparse

from ssta_model.analysis.performance import benchmark

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--root", default="runs/sst_performance_study")
parser.add_argument("--factor", type=int, choices=[1, 2, 4], default=1)
parser.add_argument("--engine", choices=["numpy", "c"], default="numpy")
parser.add_argument("--days", type=int, choices=[0, 7], default=0)
parser.add_argument(
    "--prepare",
    action="store_true",
    help="Profile and prepare native February caches first",
)
if __name__ == "__main__":
    options = parser.parse_args()
    if options.prepare:
        from ssta_model.analysis.performance_inputs import prepare_profile

        prepare_profile(options.root)
    benchmark(options.root, options.factor, options.engine, options.days)
