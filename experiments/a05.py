"""A05 frozen chain and offline stages, from repository root."""

import argparse
import resource
import shutil
import subprocess
import time
import tomllib
from pathlib import Path

import a03

from ssta_model import atmospheric_representation as e
from ssta_model.analysis import connectivity_pair as p
from ssta_model.data.prepare import checksum

BASE = Path("runs/a05")
CFG = Path("configs/a05.toml")
DEC = BASE / "declaration.json"
S = Path("runs/scientific_analysis")
RAW = Path("data/raw/atmosphere")


def freeze():
    plan = tomllib.loads(CFG.read_text())
    seal = Path("runs/a04c/completion.json")
    assert checksum(seal) == plan["receipt"]
    prev = p.read(seal)
    assert (
        prev["verified_remote_main"]
        == prev["published"]
        == plan["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    prior = seal.with_name("declaration.json")
    assert checksum(prior) == prev["products"][str(prior)][0]
    inputs = p.read(prior)["inputs"]
    for k, (old, new) in prev["authorized_live_changes"].items():
        assert inputs[k] == old
        inputs[k] = new
    inputs.update(prev["source"])
    inputs.update({k: v[0] for k, v in prev["products"].items()})

    def add(f, v=None):
        v = v or checksum(f)
        assert inputs.setdefault(str(f), v) == v

    for f in [
        seal,
        CFG,
        S / "v03b_expanded_seasonal_forcing/input_provenance.json",
        *Path("docs").glob("v0[34]*.md"),
        *Path("configs").glob("v03b*.toml"),
        *Path("src/ssta_model").rglob("*.py"),
    ]:
        add(f)
    for stage, sha in [
        ("v04d", "acba7e9280e855cc674dd9e0b4a2cc64eaead381d5258f3707dfb413a8a4ab7f"),
        ("v04e", "7e4dbf7645d49d9626804c9465aa4c75b5d46a034ec17624a6438fcf9219adc3"),
        ("v04f", "e3da7618a650df64c28dc79c1fc2d2f61a5b4b6c76c276cb77e6cf72369d4bde"),
    ]:
        f = next(S.glob(stage + "_*/integrity.json"))
        add(f, sha)
        for k, v in p.read(f).items():
            if k.endswith(
                (
                    "forcing_inputs.json",
                    "monthly_forcing.nc",
                    "recommended_basis.nc",
                    "source_verification.json",
                    "scientific_decision.json",
                )
            ):
                add(k, v)
    provenance = p.read(S / "v03b_expanded_seasonal_forcing/input_provenance.json")
    for f, prefix in [
        ("era5_mslp_original.nc", "2374"),
        ("era5_surface_flux_and_stress_original.nc", "3fa9"),
    ]:
        (v,) = [v for k, v in provenance.items() if Path(k).name.startswith(prefix)]
        add(RAW / f, v)
    for k, v in p.read(Path(e.DESTINATION) / "forcing_inputs.json").items():
        if "globetest" not in k:
            add(Path(k).relative_to(Path.cwd()), v)
        elif "/joint/" in k:
            h = "north" if "northern" in k else "south"
            name = Path(k).stem.split("_")[0]
            add(
                (
                    Path("data/processed/mslp_original")
                    if name == "turbulent"
                    else RAW / "mslp_wind_stress_regression"
                )
                / f"{h}_{name}.nc",
                v,
            )
    a03.verify(inputs)
    BASE.mkdir()
    p.save(
        DEC,
        dict(
            inputs=inputs,
            plan=plan,
            free=shutil.disk_usage(".").free,
            status="clean main == remote before A05 additions",
        ),
    )
    print(len(inputs), checksum(DEC))


def verified():
    assert (
        checksum(DEC)
        == "9c36eacbe02c46533de9ff225a63e4b53b18a0235bc1d40c2b7bd8e258f1946e"
    )
    data = p.read(DEC)["inputs"]
    a03.verify(data)
    return data


def run(arg):
    from ssta_model.analysis import pressure_span as span

    start = time.perf_counter()
    verified()
    out = BASE / arg
    out.mkdir()
    cfg = e.annual_config(Path("."))["inputs"]
    for h in ("north", "south"):
        span.pressure(h, Path(cfg[h + "_basis"]), out)
    p.save(
        out / "receipt.json",
        dict(
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(f): checksum(f) for f in out.iterdir()},
            source=checksum(Path(span.__file__)),
        ),
    )


def audit(folder, module):
    receipt = p.read(folder / "receipt.json")
    assert receipt["source"] == checksum(Path(module.__file__))
    a03.verify(receipt["files"])


def source(arg):
    from ssta_model.analysis import atmosphere_targets as target
    from ssta_model.analysis import pressure_span as span

    start = time.perf_counter()
    verified()
    pressure = BASE / "pressure"
    audit(pressure, span)
    out = BASE / arg
    out.mkdir()
    h = arg.split("_")[0]
    target.process(h, pressure, out)
    p.save(
        out / "receipt.json",
        dict(
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(f): checksum(f) for f in out.iterdir()},
            source=checksum(Path(target.__file__)),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage")
    arg = parser.parse_args().stage
    assert __debug__ and arg.isidentifier() and shutil.disk_usage(".").free > 22e9
    if arg == "freeze":
        freeze()
    elif arg.startswith("pressure"):
        run(arg)
    elif arg.split("_")[0] in ("north", "south"):
        source(arg)
    else:
        raise ValueError(arg)
