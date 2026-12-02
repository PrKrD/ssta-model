"""Explicit bounded recovery and one continuous recovered V02 baseline."""

import argparse

from ssta_model.analysis.recovered_baseline import (
    analyse,
    review_monitors,
    seal,
    verify,
)
from ssta_model.data.recovered_baseline_display import publish
from ssta_model.paths import project_root
from ssta_model.recovered_baseline import fallback, production, recover

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "recover",
            "production",
            "fallback",
            "analyse",
            "review",
            "seal",
            "publish",
            "verify",
        ],
    )
    p.add_argument("--hemisphere", choices=["north", "south"])
    a = p.parse_args()
    if a.action == "fallback":
        print(fallback(project_root(), a.hemisphere))
    else:
        print(
            {
                "recover": recover,
                "production": production,
                "analyse": analyse,
                "review": review_monitors,
                "seal": seal,
                "publish": publish,
                "verify": verify,
            }[a.action](project_root())
        )
