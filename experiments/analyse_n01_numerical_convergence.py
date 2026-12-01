"""Analyse completed N01 bounded runs without advancing any model."""

import argparse

from ssta_model.analysis.numerical_convergence import analyse, assess
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assessment-only", action="store_true")
    args = parser.parse_args()
    if not args.assessment_only:
        analyse(project_root())
    assess(project_root())
