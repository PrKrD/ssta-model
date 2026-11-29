"""Fixed two-year timestep study; reuse validated cases, never overwrite runs."""

import json
import os
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.global_advection_diagnostics import analyse
from ssta_model.data.historical_export import export_historical
from ssta_model.data.prepare import checksum


def validate_case(folder, days=None):
    summary_path = folder / "summary.json"
    if not folder.exists():
        return False
    if not summary_path.is_file():
        raise ValueError(f"Existing incomplete run preserved: {folder}")
    summary = json.loads(summary_path.read_text())
    if summary["status"] != "complete":
        raise ValueError(f"Existing failed/incomplete run preserved: {folder}")
    config = summary["configuration"]
    if (
        config["experiment"]["start_month"] != "1979-01"
        or config["experiment"]["end_month"] != "1980-12"
    ):
        raise ValueError("Unexpected existing run period")
    if config.get("coupling", {}).get("max_interval_days") != days:
        raise ValueError("Existing run has another coupling policy")
    for h in ["north", "south"]:
        path = folder / f"{h}_sst.nc"
        if checksum(path) != summary["hemispheres"][h]["output_sha256"]:
            raise ValueError(f"Existing output integrity failure: {path}")
        with xr.open_dataset(path) as d:
            assert d.sizes["time"] == 23
            assert (
                d.forcing_month.values.tolist()
                == np.arange("1979-02", "1981-01", dtype="datetime64[M]")
                .astype(str)
                .tolist()
            )
            assert (
                d.time_bounds.values[:, 1] - d.time_bounds.values[:, 0]
            ).sum() / np.timedelta64(1, "D") == 700
    return True


def export_case(folder):
    destination = folder / "display"
    if destination.exists():
        manifest = json.loads((destination / "manifest.json").read_text())
        assert len(manifest["months"]) == 24
        for source, digest in manifest["source_sha256"].items():
            if checksum(source) != digest:
                raise ValueError("Existing display source integrity failure")
        for frame in manifest["frames"]:
            assert checksum(destination / frame["file"]) == frame["sha256"]
        return
    export_historical(folder, Path("data/processed"), destination)


def run_policy(config_path, days):
    with Path(config_path).open("rb") as stream:
        spec = tomllib.load(stream)
    if days not in [7, 3] or spec["experiment"] != {
        "start_month": "1979-01",
        "end_month": "1980-12",
    }:
        raise ValueError("Only the seven/three-day two-year study is authorized")
    monthly = Path(spec["inputs"]["monthly_pilot"])
    root = Path(spec["output"]["directory"])
    if not root.resolve().is_relative_to(Path("runs").resolve()):
        raise ValueError("Outputs must stay under runs/")
    if days == 3 and not (root / "7day/diagnostics.json").is_file():
        raise ValueError("Assess the completed seven-day study before three-day runs")
    for case in ["A", "B", "C"]:
        validate_case(monthly / case)
    folder = root / f"{days}day"
    folder.mkdir(parents=True, exist_ok=True)
    pilot = json.loads((monthly / "pilot.json").read_text())
    if not (folder / "pilot.json").exists():
        (folder / "pilot.json").write_text(json.dumps(pilot, indent=2))
    todo = []
    for case in ["A", "B", "C"]:
        target = folder / case
        if validate_case(target, days):
            print(f"Reusing validated {target}", flush=True)
            export_case(target)
            continue
        definition = (monthly / f"{case}.toml").read_text()
        definition = definition.replace(str(monthly / case), str(target)).replace(
            f"global_muscl_pilot_{case}", f"global_muscl_{days}day_{case}"
        )
        definition += f"\n[coupling]\nmax_interval_days = {days}.0\n"
        path = folder / f"{case}.toml"
        if path.exists() and path.read_text() != definition:
            raise ValueError("Existing case definition differs")
        path.write_text(definition)
        todo.append((case, path))
    env = {
        **os.environ,
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    }
    processes = {}
    logs = []
    try:
        for case, path in todo:
            log = (folder / f"{case}.log").open("x")
            logs.append(log)
            processes[case] = subprocess.Popen(
                [
                    sys.executable,
                    "-m",
                    "ssta_model.analysis.global_advection",
                    "--worker",
                    str(path),
                ],
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
            )
        while processes:
            for case, process in list(processes.items()):
                if process.poll() is not None:
                    if process.returncode:
                        raise RuntimeError(
                            f"{days}-day case {case} failed; inspect its log"
                        )
                    validate_case(folder / case, days)
                    export_case(folder / case)
                    print(f"Completed/exported {days}-day case {case}", flush=True)
                    del processes[case]
            if processes:
                time.sleep(1)
    finally:
        for process in processes.values():
            if process.poll() is None:
                process.terminate()
        for log in logs:
            log.close()
    if not (folder / "diagnostics.json").exists():
        analyse(folder)
    return folder
