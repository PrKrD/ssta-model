"""Separately resumable offline phases for the completed V04-L pair."""

import argparse

from ssta_model.analysis import long_reference as analysis
from ssta_model.analysis.long_reference_figures import figures
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "aggregate",
            "primary",
            "observations",
            "long",
            "spectra",
            "figures",
            "all",
        ],
    )
    a = p.parse_args()
    root = project_root()
    actions = {
        "aggregate": analysis.aggregate,
        "primary": analysis.primary_history,
        "observations": analysis.compare_observations,
        "long": analysis.long_statistics,
        "spectra": analysis.spectra,
        "figures": figures,
    }
    for key in list(actions) if a.action == "all" else [a.action]:
        print("Starting offline phase", key, flush=True)
        result = actions[key](root)
        print(
            "Completed offline phase",
            key,
            "complete=",
            result["complete"] if result is not None else True,
            flush=True,
        )
