"""Run S04 endpoint/preflight tests, then the three approved blended integrations."""

import argparse

from ssta_model.blended_advection import run
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight-only", action="store_true")
    args = parser.parse_args()
    run(project_root(), preflight_only=args.preflight_only)
