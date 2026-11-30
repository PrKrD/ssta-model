"""Validate transport physics and one-month refinement before two-year previews."""

from ssta_model.analysis.time_varying_ekman import validate_physics
from ssta_model.paths import project_root

if __name__ == "__main__":
    result = validate_physics(project_root())
    print("Physics/refinement validation seconds", result["seconds"])
