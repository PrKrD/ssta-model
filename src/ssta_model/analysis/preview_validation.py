"""Two independent monthly comparisons to saved native seven-day experiments."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.performance import statistics
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.preview import aggregate
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.interactive import DEFAULT_GAMMA
from ssta_model.physics.masked_advection import MaskedMUSCL


def validate(root):
    root = Path(root).resolve()
    cache, manifest, preparation = prepare_cache(root)
    kernel, acceleration = load_kernel(root / "runs/advection_kernel_cache")
    results = {
        "preparation": preparation,
        "acceleration": acceleration,
        "static_identity": manifest["identity"],
        "cases": [],
    }
    for hemisphere in ["north", "south"]:
        data, geometry, _ = load_cached(cache, hemisphere)
        stepper = diffusion_stepper(geometry, data, DEFAULT_GAMMA, 1000.0)
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        with (
            xr.open_dataset(
                root
                / f"runs/global_advection_timestep_review/7day/B/{hemisphere}_sst.nc"
            ) as native,
            xr.open_dataset(
                root
                / f"runs/global_advection_timestep_review/7day/A/{hemisphere}_sst.nc"
            ) as control,
            xr.open_dataset(
                root / f"runs/historical_surface_flux_bilinear_h/{hemisphere}_sst.nc"
            ) as baseline,
        ):
            valid = native.input_valid.values == 1
            weights = native.cell_area.values * native.H.values

            def coarse(field):
                return aggregate(
                    field, weights, data["native_mapping"], data["H"].shape, valid
                )

            for month in ["1979-02", "1979-08"]:
                index = list(native.forcing_month.values.astype(str)).index(month)
                initial = coarse(
                    native.initial_sst_anomaly.values
                    if index == 0
                    else native.sst_anomaly.isel(time=index - 1).values
                )
                control_initial = coarse(
                    control.initial_sst_anomaly.values
                    if index == 0
                    else control.sst_anomaly.isel(time=index - 1).values
                )
                reference = coarse(native.sst_anomaly.isel(time=index).values)
                reference_control = coarse(control.sst_anomaly.isel(time=index).values)
                before = coarse(
                    baseline.initial_sst_anomaly.values
                    if index == 0
                    else baseline.sst_anomaly.isel(time=index - 1).values
                )
                after = coarse(baseline.sst_anomaly.isel(time=index).values)
                forcing = np.einsum("k,kij->ij", data["pcs"][index + 1], data["beta"])
                old, budget = advance_month(
                    data,
                    stepper,
                    grid,
                    initial,
                    forcing,
                    month,
                    DEFAULT_GAMMA,
                    before,
                    after,
                )
                coarse_control, control_budget = advance_month(
                    data, stepper, None, control_initial, forcing, month, DEFAULT_GAMMA
                )
                matched, _ = advance_month(
                    data, stepper, None, initial, forcing, month, DEFAULT_GAMMA
                )
                candidate, candidate_budget = advance_month(
                    data,
                    stepper,
                    grid,
                    initial,
                    forcing,
                    month,
                    DEFAULT_GAMMA,
                    initial,
                    matched,
                )
                longitude = (data["longitude"] + 180) % 360 - 180
                region = (
                    data["active"]
                    & (abs(data["latitude"][:, None]) >= 30)
                    & (abs(data["latitude"][:, None]) <= 60)
                    & (longitude[None, :] >= -80)
                    & (longitude[None, :] <= 0)
                )
                row = {
                    "hemisphere": hemisphere,
                    "month": month,
                    "state": statistics(old, reference, data["area"], data["active"]),
                    "response": statistics(
                        old - coarse_control,
                        reference - reference_control,
                        data["area"],
                        data["core"],
                    ),
                    "front_region": statistics(old, reference, data["area"], region),
                    "boundary_policy_change": statistics(
                        candidate, old, data["area"], data["active"]
                    ),
                    "budget": budget,
                    "matched_boundary_budget": candidate_budget,
                    "control_budget": control_budget,
                    "coverage_fraction": float(
                        data["area"][data["core"]].sum() / data["area"].sum()
                    ),
                }
                results["cases"].append(row)
                if row["state"]["correlation"] < 0.95 or row["state"]["rmse_K"] > 0.2:
                    raise RuntimeError("Preview short-validation pattern gate failed")
                print(
                    hemisphere,
                    month,
                    row["state"]["rmse_K"],
                    row["state"]["correlation"],
                    flush=True,
                )
    results["passed"] = True
    results["interpretation"] = (
        "Independent February/August clips, initialized from corresponding native B and A previous states. Legacy boundary matches saved native seven-day operator policy. Matched-control boundary change tested separately; not a two-year coarse error estimate."
    )
    (root / "runs/interactive_sst_preview/validation.json").write_text(
        json.dumps(results, indent=2)
    )
    return results
