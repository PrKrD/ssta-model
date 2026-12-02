"""Bounded, read-only-input physical circulation and boundary audit."""

import argparse

from ssta_model.circulation_consistency import (
    analyse,
    completion,
    figures,
    prepare,
    verify,
)
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["prepare", "analyse", "completion", "figures", "verify"]
    )
    action = parser.parse_args().action
    print(
        {
            "prepare": prepare,
            "analyse": analyse,
            "completion": completion,
            "figures": figures,
            "verify": verify,
        }[action](project_root())
    )
