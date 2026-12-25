"""Read original monthly ERA5 stress in place; do not duplicate or refit it."""

from ssta_model.analysis.wind_stress_validation import validate_observations
from ssta_model.data.original_sources import scientific_source
from ssta_model.paths import project_root

if __name__ == "__main__":
    root = project_root()
    result = validate_observations(
        root,
        scientific_source(root, "backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc"),
    )
    print("Validation seconds", result["seconds"])
