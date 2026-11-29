"""Bounded two-month validation; never starts a new native experiment."""

from pathlib import Path

from ssta_model.analysis.preview_validation import validate

if __name__ == "__main__":
    validate(Path(__file__).resolve().parents[1])
