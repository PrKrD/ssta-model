"""Run the independent, read-only circulation reconstruction audit."""

import argparse
from pathlib import Path

from ssta_model.analysis.circulation_reconstruction import plot_diagnostics, reconstruct

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old-repository", required=True, type=Path)
    parser.add_argument(
        "--output", default=Path("runs/circulation_reconstruction"), type=Path
    )
    parser.add_argument(
        "--cached-stress",
        action="store_true",
        help="Reuse this audit’s generated interval means, skipping raw IO",
    )
    parser.add_argument("--figures", action="store_true")
    args = parser.parse_args()
    if not args.output.resolve().is_relative_to(Path("runs").resolve()):
        parser.error("Output must stay under ignored runs/")
    reconstruct(args.old_repository, args.output, args.cached_stress)

    if args.figures:
        plot_diagnostics(args.output)
