"""V01 independent verification products; never rerun or overwrite old science."""

import argparse

from ssta_model import transport_verification as workflow
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=[
            "prepare",
            "controlled",
            "supplement",
            "real",
            "paint",
            "coverage",
            "gaps",
            "figures",
            "completion",
            "verify",
        ],
    )
    action = parser.parse_args().action
    print(getattr(workflow, action)(project_root()))
