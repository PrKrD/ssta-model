"""Read-only S01 snapshot diagnostics; never regenerates scientific inputs."""

import argparse

from ssta_model.analysis.transport_tendencies import run
from ssta_model.paths import project_root

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", help="New ignored analysis directory (must not exist)"
    )
    args = parser.parse_args()
    run(project_root(), args.output)
