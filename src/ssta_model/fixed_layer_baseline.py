"""V02 continuous zero-initialized fixed-layer experiment and mandatory warm gate."""

import os
import shutil
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_cnes_transport import runtime, settings
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.monthly import CONFIG as CONFIG
from ssta_model.monthly import PROCESSES as PROCESSES
from ssta_model.monthly import CellProbe as CellProbe
from ssta_model.monthly import MonthlyRunner as MonthlyRunner
from ssta_model.monthly import StageMonitor as StageMonitor
from ssta_model.monthly import checked_quadrature as checked_quadrature
from ssta_model.monthly import geometry_identity as geometry_identity
from ssta_model.monthly import implicit_increments as implicit_increments
from ssta_model.targeted_convergence import OLD, compare, read
from ssta_model.zero_initialized_policy import DESTINATION as G3

DESTINATION = "runs/scientific_analysis/v02_fixed_layer_baseline"
RHO_CP = 1025.0 * 3990.0


def prepare(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, before)
    cfg = tomllib.loads((root / CONFIG).read_text())
    assert cfg["numerics"] == {
        "implicit_method": "crank_nicolson",
        "splitting": "ABA",
        "maximum_days": 1.0,
        "cfl": 0.25,
        "cg_rtol": 1e-14,
    }
    assert cfg["simulation"] == {
        "first_month": "1979-02",
        "last_month": "1984-01",
        "integrations": 60,
        "saved_states": 61,
        "initialization": "zero",
        "developed_check_month": "1980-02",
        "developed_reference_days": 0.25,
    }
    context = load_context(root)
    items = runtime(root, context, settings(root))
    if not (out / "definition.json").exists():
        for h, item in items.items():
            assert (
                item["circulation_selection"]
                == read(root / OLD / f"G3_{h}_1.0/execution.json")["source_selection"]
            )
            data = item["data"]
            initial = np.where(data["active"], 0.0, np.nan)
            xr.Dataset(
                {
                    "temperature_anomaly": (("latitude", "longitude"), initial),
                    **{
                        k: (
                            ("latitude", "longitude"),
                            data[k].astype("i1")
                            if k in ["active", "core"]
                            else data[k],
                        )
                        for k in ["H", "area", "active", "core"]
                    },
                    "volume": (("latitude", "longitude"), data["area"] * data["H"]),
                },
                coords={"latitude": data["latitude"], "longitude": data["longitude"]},
                attrs={
                    "initial_time": "1979-02-01T00:00:00",
                    "meaning": "Exact zero fixed-layer anomaly, not zero absolute temperature; initial tendencies unavailable",
                },
            ).to_netcdf(out / f"{h}_geometry_initial.nc")
        code = code_records(root)
        snapshot = out / "execution_sources"
        snapshot.mkdir()
        for name, digest in code.items():
            target = snapshot / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, target)
            assert checksum(target) == digest
        write_json(
            out / "definition.json",
            {
                "configuration": cfg,
                "configuration_sha256": checksum(root / CONFIG),
                "code_sha256": code,
                "base_commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=root, text=True
                ).strip(),
                "physical_parameters": configuration(root)[1],
                "selection": {h: x["circulation_selection"] for h, x in items.items()},
                "geometry_identity": {
                    h: geometry_identity(x) for h, x in items.items()
                },
                "original_gate": str(Path(G3) / "acceptance_gate.json"),
            },
        )
    return context, items


def develop(root):
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use single-thread settings")
    out = root / DESTINATION
    context, items = prepare(root)
    runners = {
        (phase, h): MonthlyRunner(root, context, item, h, control=phase == "control")
        for phase in ["control", "model"]
        for h, item in items.items()
    }
    states = {
        (phase, h): np.where(item["data"]["active"], 0.0, np.nan)
        for phase in ["control", "model"]
        for h, item in items.items()
    }
    # Month13 is February1980, after12 completed continuous months.
    for i in range(1, 14):
        for h in items:
            before = states["control", h]
            after = runners["control", h].month(
                i,
                before,
                None,
                None,
                out / "control" / h / str(BASELINE_MONTHS[i]),
                detailed=i == 13,
            )
            states["control", h] = after
            states["model", h] = runners["model", h].month(
                i,
                states["model", h],
                before,
                after,
                out / "model" / h / str(BASELINE_MONTHS[i]),
                detailed=i == 13,
            )
            print("V02", h, i, str(BASELINE_MONTHS[i]), flush=True)
    reports = {}
    for h, item in items.items():
        with xr.open_dataset(out / "model" / h / "1980-01/states.nc") as ds:
            initial = ds.temperature_anomaly.values[-1].copy()
        with xr.open_dataset(out / "control" / h / "1980-01/states.nc") as ds:
            previous = ds.temperature_anomaly.values[-1].copy()
        with xr.open_dataset(out / "control" / h / "1980-02/states.nc") as ds:
            following = ds.temperature_anomaly.values[-1].copy()
        fine = out / "developed_check" / h
        MonthlyRunner(root, context, item, h, days=0.25).month(
            13, initial, previous, following, fine, detailed=True
        )
        report = compare(
            root,
            item,
            h,
            out / "model" / h / "1980-02",
            fine,
            f"developed_{h}",
            destination=DESTINATION,
        )
        reports[h] = report
        print("Developed gate", h, report["all_passed"], report["failures"], flush=True)
    passed = all(r["all_passed"] for r in reports.values())
    write_json(
        out / "developed_gate.json",
        {
            "passed": passed,
            "month": "1980-02",
            "days_compared": list(range(1, 30)),
            "criteria": {"rms_K": 0.005, "p99_K": 0.01, "maximum_K": 0.05},
            "failures": {h: r["failures"] for h, r in reports.items()},
            "principal_boundary": "Same one-day control endpoints, identical original monthly interpolation",
            "warm_starts": "Exact state after12 continuous monthly integrations; principal month13 reused, not rerun",
            "continue_remaining_years": passed,
            "no_policy_splicing": True,
        },
    )
    if not passed:
        write_json(
            out / "acceptance_gate.json",
            {
                "authoritative_final_gate": True,
                "accepted": False,
                "published": False,
                "reason": "Developed-state per-date temporal accuracy gate failed",
                "completed_main_months": 13,
                "completed_control_months": 13,
                "five_year_completion": False,
                "remaining_years_started": False,
                "developed_gate": "developed_gate.json",
            },
        )
    return passed
