"""Read-only circulation sensitivity and advection-readiness audit."""

import argparse
from pathlib import Path

from ssta_model.analysis.circulation_sensitivity import audit

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--input",
        type=Path,
        default=Path("data/processed/mean_circulation_era5_1979_2025.nc"),
    )
    p.add_argument(
        "--output",
        type=Path,
        default=Path("runs/circulation_physical_sensitivity_audit"),
    )
    a = p.parse_args()
    if not a.output.resolve().is_relative_to(Path("runs").resolve()):
        p.error("Diagnostics must stay under ignored runs/")
    audit(a.input, a.output)
