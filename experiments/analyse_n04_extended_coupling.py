"""N04 assessment and four compact figure families; no integrations."""

import argparse

from ssta_model.analysis.extended_coupling import analyse, finish
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["analyse", "finish"], nargs="?", default="analyse"
    )
    args = parser.parse_args()
    {"analyse": analyse, "finish": finish}[args.action](project_root())
