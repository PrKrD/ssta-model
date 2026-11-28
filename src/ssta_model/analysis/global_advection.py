"""Controlled global-grid pilot definitions, validation and monthly diagnostics."""

import argparse
import json
import os
import resource
import subprocess
import sys
import time
import tomllib
from pathlib import Path

from ssta_model.core.simulation import run_experiment
from ssta_model.data.prepare import checksum


def define_cases(config):
    with Path(config).open("rb") as stream:
        pilot = tomllib.load(stream)
    if pilot["experiment"] != {"start_month": "1979-01", "end_month": "1980-12"}:
        raise ValueError("Only the two-year pilot is authorized")
    output = Path(pilot["output"]["directory"])
    if not output.resolve().is_relative_to(Path("runs").resolve()):
        raise ValueError("Generated outputs must be under runs/")
    output.mkdir(parents=True, exist_ok=False)
    base = Path(pilot["inputs"]["baseline_configuration"]).read_text()
    for case in ["A", "B", "C"]:
        section = ""
        lines = []
        for line in base.splitlines():
            if line.startswith("["):
                section = line.strip()
            if section == "[experiment]" and line.startswith("name ="):
                line = f'name = "global_muscl_pilot_{case}"'
            if section == "[experiment]" and line.startswith("end_month ="):
                line = 'end_month = "1980-12"'
            if section == "[output]" and line.startswith("directory ="):
                line = f'directory = "{output / case}"'
            lines.append(line)
        lines += ["", "[advection]", f"enabled = {'false' if case == 'A' else 'true'}"]
        if case != "A":
            for key in ["circulation", "baseline_directory"]:
                lines.append(f'{key} = "{pilot["inputs"][key]}"')
            split = (
                "surface_then_advection" if case == "B" else "advection_then_surface"
            )
            lines += [
                f'split_order = "{split}"',
                f"cfl = {pilot['numerics']['muscl_absolute_cfl']}",
            ]
        (output / f"{case}.toml").write_text("\n".join(lines) + "\n")
    protected = [Path(config), Path(pilot["inputs"]["circulation"])]
    protected += [
        Path(pilot["inputs"]["baseline_directory"]) / f"{h}_sst.nc"
        for h in ["north", "south"]
    ]
    protected += list(Path("data/processed").glob("*.nc"))
    metadata = {"pilot": pilot, "protected": {str(p): checksum(p) for p in protected}}
    (output / "pilot.json").write_text(json.dumps(metadata, indent=2))
    return output


def worker(config):
    result = run_experiment(config)
    output = Path(result["configuration"]["output"]["directory"])
    (output / "cost.json").write_text(
        json.dumps(
            {
                "runtime_seconds": result["runtime_seconds"],
                "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                * (1 if sys.platform == "darwin" else 1024),
            },
            indent=2,
        )
    )


def launch(config):
    output = define_cases(config)
    env = {
        **os.environ,
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    }
    processes, logs = {}, []
    try:
        for case in ["A", "B", "C"]:
            log = (output / f"{case}.log").open("w")
            logs.append(log)
            processes[case] = subprocess.Popen(
                [
                    sys.executable,
                    "-m",
                    __name__,
                    "--worker",
                    str(output / f"{case}.toml"),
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
                            f"Pilot {case} failed; inspect {output / case}.log"
                        )
                    print(f"Completed global case {case}", flush=True)
                    del processes[case]
            if processes:
                time.sleep(1)
    finally:
        for process in processes.values():
            if process.poll() is None:
                process.terminate()
        for log in logs:
            log.close()
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", type=Path, required=True)
    worker(parser.parse_args().worker)
