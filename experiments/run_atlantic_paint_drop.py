"""Generate protected synthetic experiments once, or verify existing products."""

import argparse
import json
from pathlib import Path

from ssta_model.paint_drop import run
from ssta_model.pinned_experiments import verify_pinned

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Check existing hashes without integrating or overwriting",
    )
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if args.verify:
        folder = root / "runs/pinned_experiments/atlantic_paint_drop"
        for case in ["mean", "variable"]:
            verify_pinned(folder / case)
        summary = json.loads((folder / "diagnostics.json").read_text())
        print(
            json.dumps(
                {
                    "verified": True,
                    "duration_days": summary["duration_days"],
                    "frames": summary["frame_count"],
                    "comparison": summary["comparison"],
                },
                indent=2,
            )
        )
    else:
        run(root)
