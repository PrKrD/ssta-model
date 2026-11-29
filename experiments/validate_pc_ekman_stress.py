"""Read original monthly ERA5 stress in place; do not duplicate or refit it."""

from pathlib import Path

from ssta_model.analysis.wind_stress_validation import validate_observations

if __name__ == "__main__":
    result = validate_observations(
        Path(__file__).resolve().parents[1],
        Path.home()
        / "Desktop/globetest/backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc",
    )
    print("Validation seconds", result["seconds"])
