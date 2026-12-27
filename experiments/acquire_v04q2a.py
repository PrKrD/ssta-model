"""Run from repository root with the approved Q2a transfer budget."""

import argparse

from ssta_model.data.ecco_acquisition import Stop, run

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Recheck local files and CMR revisions; never download science data.",
    )
    args = parser.parse_args()
    try:
        raise SystemExit(0 if run(verify_only=args.verify_only) else 1)
    except Exception as exc:
        raise SystemExit(
            str(exc) if isinstance(exc, Stop) else type(exc).__name__
        ) from None
