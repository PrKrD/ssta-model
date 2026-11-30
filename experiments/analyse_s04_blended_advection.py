"""Analyse and publish completed S04 blends without rerunning the integrations."""

import argparse

from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--publish-only", action="store_true")
    action.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        from ssta_model.data.blended_advection_display import verify

        print(verify(project_root()))
    else:
        if not args.publish_only:
            from ssta_model.analysis.blended_advection import analyse

            analyse(project_root())
        from ssta_model.data.blended_advection_display import publish

        publish(project_root())
