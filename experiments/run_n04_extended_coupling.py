"""N04 bounded screen and conditional confirmation; never repeat existing science."""

import argparse

from ssta_model import extended_coupling
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "screen", "benchmark", "verify"])
    args = parser.parse_args()
    print(getattr(extended_coupling, args.action)(project_root()))
