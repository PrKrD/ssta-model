"""Analyse completed S02 states, then publish immutable viewer packages."""

import argparse

from ssta_model.analysis.historical_transport import analyse
from ssta_model.data.historical_transport_display import publish, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--publish-only", action="store_true")
    action.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    root = project_root()
    if args.verify:
        print(verify(root))
    else:
        if not args.publish_only:
            analyse(root)
        publish(root)
