"""Bounded offline audit; --summarize-only never integrates or registers a model."""

import argparse
from pathlib import Path

from ssta_model.analysis.obduction_sensitivity import run_audit, summarize_saved_audit

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summarize-only", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if not args.summarize_only:
        run_audit(root)
    result = summarize_saved_audit(root)
    print(
        f"Saved audit: {result['seconds']:.2f}s numerical/diagnostic stage; no viewer registrations"
    )
