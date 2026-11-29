"""Validate transport physics and one-month refinement before two-year previews."""

from pathlib import Path

from ssta_model.analysis.time_varying_ekman import validate_physics

if __name__ == "__main__":
    result = validate_physics(Path(__file__).resolve().parents[1])
    print("Physics/refinement validation seconds", result["seconds"])
