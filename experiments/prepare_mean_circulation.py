"""Prepare a separate offline circulation candidate, never run SST integration."""

import argparse
from pathlib import Path

from ssta_model.data.mean_circulation import prepare
from ssta_model.paths import project_root, resolve_path

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wind-source", type=Path, required=True)
    p.add_argument("--mdt-source", type=Path, required=True)
    p.add_argument(
        "--output",
        type=Path,
        default=Path("data/processed/mean_circulation_era5_1979_2025.nc"),
    )
    p.add_argument(
        "--diagnostics", type=Path, default=Path("runs/mean_circulation_preparation")
    )
    p.add_argument(
        "--config",
        type=Path,
        default=Path("configs/historical_surface_flux_bilinear_h.toml"),
    )
    a = p.parse_args()
    if not a.diagnostics.resolve().is_relative_to(Path("runs").resolve()):
        p.error("Diagnostics must stay under ignored runs/")
    prepare(
        resolve_path(project_root(), a.wind_source),
        resolve_path(project_root(), a.mdt_source),
        a.output,
        a.diagnostics,
        a.config,
    )
