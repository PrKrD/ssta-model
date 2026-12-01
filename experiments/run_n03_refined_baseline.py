"""N03 one-run workflow; existing evidence is never overwritten."""

import argparse

from ssta_model.data.refined_baseline_display import verify_publication as verify
from ssta_model.paths import project_root
from ssta_model.refined_baseline import integrate, prepare

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "run", "verify"])
    args = parser.parse_args()
    print(
        {"prepare": prepare, "run": integrate, "verify": verify}[args.action](
            project_root()
        )
    )
