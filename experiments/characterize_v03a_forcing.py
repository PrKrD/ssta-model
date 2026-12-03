"""Characterize existing forcing or verify products; never run the model."""

import argparse

from ssta_model.atmospheric_forcing_characterization import finalize, process, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["process", "finalize", "verify"])
    a = p.parse_args()
    print(
        {"process": process, "finalize": finalize, "verify": verify}[a.action](
            project_root()
        )
    )
