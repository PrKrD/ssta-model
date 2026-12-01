"""Run one explicit N01 numerical investigation stage; existing products are protected."""

import argparse

from ssta_model.numerical_convergence import prepare, run, solver_audit, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "solver", "run", "verify"])
    args = parser.parse_args()
    result = {"prepare": prepare, "solver": solver_audit, "run": run, "verify": verify}[
        args.action
    ](project_root())
    if args.action == "verify":
        print(result)
