"""Prepare or read-only verify the independent O01-T conversion."""

import argparse

from ssta_model.argo_potential_temperature import process, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["process", "verify"])
    args = p.parse_args()
    print({"process": process, "verify": verify}[args.action](project_root()))
