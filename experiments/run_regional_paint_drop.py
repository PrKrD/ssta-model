"""Generate or verify one protected regional experiment, without touching Atlantic."""

import argparse
import json
from pathlib import Path

from ssta_model.paint_drop import REGIONS, run
from ssta_model.pinned_experiments import verify_pinned

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--region", choices=[key for key in REGIONS if key != "atlantic"], required=True
    )
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    destination = root / f"runs/pinned_experiments/{args.region}_paint_drop"
    if args.verify:
        verify_pinned(destination / "variable")
        print(json.dumps({"region": args.region, "verified": True}))
    else:
        try:
            result = run(root, args.region)
            verify_pinned(destination / "variable")
            print(
                json.dumps(
                    {
                        "region": args.region,
                        "verified": True,
                        "final": result["variable"]["frames"][-1],
                    }
                )
            )
        except Exception as error:
            failure = root / "runs/paint_drop_audit/failures"
            failure.mkdir(parents=True, exist_ok=True)
            (failure / f"{args.region}.json").write_text(
                json.dumps(
                    {
                        "region": args.region,
                        "error": str(error),
                        "partial_output": str(destination),
                    }
                )
            )
            raise
