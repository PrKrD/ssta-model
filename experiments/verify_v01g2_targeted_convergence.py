"""Explicit bounded V01-G2 actions; never launches V02."""

import argparse

from ssta_model.analysis.targeted_convergence import finish, seal, verify
from ssta_model.paths import project_root
from ssta_model.targeted_convergence import (
    confirmation,
    early,
    setup,
    zero_confirmation,
)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=["quarter", "eighth", "confirm", "zero", "report", "seal", "verify"],
    )
    a = p.parse_args()
    if a.action in {"quarter", "eighth"}:
        early(project_root(), eighth=a.action == "eighth")
    elif a.action == "confirm":
        confirmation(project_root())
    elif a.action == "zero":
        zero_confirmation(project_root())
    elif a.action == "report":
        _, _, items = setup(project_root())
        print(finish(project_root(), items))
    elif a.action == "seal":
        print(seal(project_root()))
    else:
        result = verify(project_root())
        print({k: v for k, v in result.items() if k != "current_code_sha256"})
