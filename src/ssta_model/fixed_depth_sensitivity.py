"""One controlled containing-cell H sensitivity on the original B0 dates."""

import os
import shutil
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.accepted_history import (
    AcceptedHistory,
    atomic_json,
    exclusive_writer,
    file_records,
    recover_or_compute,
    verify_files,
)
from ssta_model.analysis.modern_circulation import geometry
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import projected_diffusion
from ssta_model.expanded_annual_forcing import setup
from ssta_model.fixed_layer_baseline import MonthlyRunner
from ssta_model.long_historical_reference import (
    REQUIRED,
    audit_case,
    endpoint,
    monthly_contract,
)
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms
from ssta_model.prescribed_subsurface_experiment import (
    MONTHS,
    SubsurfaceSource,
    provider,
)
from ssta_model.zero_initialized_policy import comparison

OUT = Path("runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity")
CONFIG = "configs/v04n_fixed_layer_depth_sensitivity.toml"
M = Path("runs/scientific_analysis/v04m_fixed_layer_depth_audit")
HEMISPHERES = ("north", "south")
PHASES = ("L_control", "L0")  # Internal shared audit labels; products are N_control/N0.


def alternative_geometry(root, h, reference):
    with (
        xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as n,
        xr.open_dataset(root / f"data/processed/{h}_surface.nc") as a,
    ):
        for key in ("latitude", "longitude"):
            np.testing.assert_array_equal(n[key], a[key])
        depth = a.H.values
        source = xr.Dataset(
            {
                "H": (n.H.dims, depth),
                "ocean": n.ocean,
                "model_cell_area": n.area,
                "model_active": n.active,
                "u_Ek": (n.M_total_x - n.M_geo_x) / a.H,
                "v_Ek": (n.M_total_y - n.M_geo_y) / a.H,
            }
        )
        native, coarse = geometry(
            source, n.u_geo.values, n.v_geo.values, np.arange(len(n.latitude))
        )
    coarse["core"] = coarse["donor_candidate"]
    for key in ("latitude", "longitude", "active", "core", "area", "native_mapping"):
        np.testing.assert_array_equal(coarse[key], reference["data"][key])
    data = {**reference["data"], **coarse}
    grid = MaskedMUSCL(
        data["area"] * data["H"],
        data["core"],
        data["east"],
        data["south"],
        kernel=reference["grid"].kernel,
        connectivity=WetFaces(native["ocean"], coarse["native_mapping"]),
    )
    exchange = paired_exchange(grid, data["area"], data["H"])
    diffusion = projected_diffusion(native, coarse, 1.0)
    np.testing.assert_array_equal(diffusion.left, reference["geometry"].left)
    np.testing.assert_array_equal(diffusion.right, reference["geometry"].right)
    np.testing.assert_allclose(
        diffusion.exchange(np.ones(len(diffusion.mass))), 0, atol=1e-7
    )
    for term in temperature_forms(
        grid, np.full(len(grid.volume), 2.0), np.full(len(grid.flux), 2.0), 2.0
    ):
        np.testing.assert_allclose(term, 0, atol=1e-7)
    rate = np.full(data["H"].shape, np.nan)
    rate.ravel()[grid.active] = grid.absolute_rate
    fields = {
        "H": data["H"],
        "east": data["east"],
        "south": data["south"],
        "lambda": exchange["lambda"],
        "divergence": exchange["divergence_m3_s"],
        "CFL_rate_s_1": rate,
    }
    with xr.open_dataset(
        root / M / "linked_v2" / f"{h}_linked_diagnostic_maps.nc"
    ) as saved:
        for key, value in fields.items():
            np.testing.assert_allclose(
                value,
                saved[f"containing_{key}"],
                rtol=3e-13,
                atol=1e-7 if key in {"east", "south", "divergence"} else 1e-12,
                equal_nan=True,
            )
    return (
        {
            **reference,
            "data": data,
            "grid": grid,
            "exchange": exchange,
            "geometry": diffusion,
            "circulation_selection": {
                **reference["circulation_selection"],
                "depth": "original containing cell",
            },
        },
        depth,
        fields,
    )


def capacity(root, need):
    free = shutil.disk_usage(root).free
    if free < need:
        raise OSError(f"V04-N storage gate: additional {need - free:,} bytes required")
    return free


def run(root, stage):
    root = Path(root)
    out = root / OUT
    cfg = tomllib.loads((root / CONFIG).read_text())
    assert all(
        os.environ.get(key) == "1"
        for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    )
    with exclusive_writer(out):
        started = perf_counter()
        if stage == "prepare":
            if (out / "qualified_inputs.json").exists():
                raise FileExistsError("Qualified V04-N inputs already sealed")
            free = capacity(
                root,
                sum(
                    cfg["resources"][k]
                    for k in ("planned_incremental_bytes", "main_reserve_bytes")
                ),
            )
        context, references = setup(root)
        items, depths, maps = {}, {}, {}
        for h in HEMISPHERES:
            items[h], depths[h], maps[h] = alternative_geometry(root, h, references[h])
        if stage == "prepare":
            from ssta_model.analysis.fixed_depth_observations import prepare_target

            for h in HEMISPHERES:
                d = items[h]["data"]
                fields = {
                    **maps[h],
                    **{key: d[key] for key in ("active", "core", "area")},
                }
                write_dataset(
                    xr.Dataset(
                        {
                            key: (
                                ("latitude", "longitude"),
                                np.asarray(value).astype("i1")
                                if np.asarray(value).dtype == bool
                                else value,
                            )
                            for key, value in fields.items()
                        },
                        coords={key: d[key] for key in ("latitude", "longitude")},
                    ),
                    out / f"{h}_geometry.nc",
                )
            metrics = prepare_target(root, out, depths)
            names = [CONFIG, *code_records(root)]
            atomic_json(
                out / "qualified_inputs.json",
                {
                    "source": {name: checksum(root / name) for name in names},
                    "products": {
                        str(p.relative_to(root)): checksum(p)
                        for p in [
                            out / "target.nc",
                            out / "overlap_weights.npz",
                            *[out / f"{h}_geometry.nc" for h in HEMISPHERES],
                        ]
                    },
                    "verified_geometry_against_V04M": True,
                    "observation_gate": metrics,
                    "available_start_bytes": free,
                    "preparation_seconds": perf_counter() - started,
                },
            )
            return
        prepared = read(out / "qualified_inputs.json")
        verify_files(root, prepared["source"] | prepared["products"])
        params = configuration(root)[1]
        assert params["gamma_w_m2_k"] == cfg["design"]["gamma_W_m2_K"]
        assert params["kappa_m2_s"] == cfg["design"]["kappa_m2_s"]
        forcing = {h: provider(root, h) for h in HEMISPHERES}

        def runner(h, phase, days):
            return MonthlyRunner(
                root,
                context,
                items[h],
                h,
                control=phase == "L_control",
                days=days,
                configuration_path=CONFIG,
                forcing_provider=forcing[h],
                months=MONTHS,
                prescribed_source_provider=None
                if phase == "L_control"
                else SubsurfaceSource(root, h, items[h], False),
            )

        keys = [
            f"{phase}/{h}/{month}"
            for month in MONTHS[1:]
            for h in HEMISPHERES
            for phase in PHASES
        ]
        history = AcceptedHistory(
            root,
            out,
            {
                "qualified_inputs_sha256": checksum(out / "qualified_inputs.json"),
                "forcing": {h: forcing[h].identity for h in HEMISPHERES},
            },
            keys,
            monthly_contract(
                root,
                out,
                MONTHS,
                cfg["numerics"]["verification_months"],
                depth_case=True,
            ),
        )
        prefix = history.verified_prefix()
        for key in keys[:prefix]:
            _, h, _ = key.split("/")
            items[h]["grid"].require_compatible(read(out / key / "execution.json"))
        if (out / "production_complete.json").exists():
            assert prefix == len(keys)
            return
        runners = {
            (h, phase): runner(h, phase, 0.5) for h in HEMISPHERES for phase in PHASES
        }
        for position, key in enumerate(keys[prefix:], prefix):
            capacity(root, cfg["resources"]["main_reserve_bytes"] + 200_000_000)
            phase, h, month = key.split("/")
            index = int(np.searchsorted(MONTHS, np.datetime64(month, "M")))
            detailed = month in cfg["numerics"]["verification_months"]
            deps = {}

            def state(which, i):
                if i == 0:
                    return np.where(items[h]["data"]["active"], 0.0, np.nan)
                path = out / which / h / str(MONTHS[i]) / "states.nc"
                deps[str(path.relative_to(root))] = checksum(path)
                return endpoint(path)

            previous = state(phase, index - 1)
            cb, ca = (
                (None, None)
                if phase == "L_control"
                else (state("L_control", index - 1), state("L_control", index))
            )

            def audit(folder, days):
                items[h]["grid"].require_compatible(read(folder / "execution.json"))
                return audit_case(
                    root,
                    folder,
                    phase,
                    h,
                    index,
                    items[h],
                    forcing[h],
                    previous,
                    cb,
                    ca,
                    days,
                    months=MONTHS,
                    configuration_path=CONFIG,
                    frozen=prepared["source"],
                    completed_states=detailed,
                )

            folder = out / key
            summary, _ = recover_or_compute(
                root,
                folder,
                REQUIRED,
                out / "interrupted",
                lambda p: runners[h, phase].month(
                    index, previous, cb, ca, p, completed_states=detailed
                ),
                lambda p: audit(p, 0.5),
            )
            verification = {}
            if detailed:
                fine = out / "refinement" / key
                recover_or_compute(
                    root,
                    fine,
                    REQUIRED,
                    out / "interrupted",
                    lambda p: runner(h, phase, 0.25).month(
                        index, previous, cb, ca, p, completed_states=True
                    ),
                    lambda p: audit(p, 0.25),
                )
                name = f"half_quarter_{phase}_{h}_{index}"
                check = comparison(
                    root, items[h], h, folder, fine, name, destination=OUT
                )
                if not check["all_passed"]:
                    raise ValueError(f"Original numerical acceptance failed: {name}")
                verification = file_records(root, fine)
                for p in out.glob(name + "*.json"):
                    verification[str(p.relative_to(root))] = checksum(p)
            history.accept(
                position,
                file_records(root, folder),
                deps,
                verification,
                summary,
            )
            print(position + 1, key, flush=True)
        if history.verified_prefix() != len(keys):
            raise ValueError("Incomplete depth history")
        atomic_json(
            out / "production_complete.json",
            {
                "accepted": len(keys),
                "completed_seconds_last_invocation": perf_counter() - started,
                "one_pair_only": True,
            },
        )
