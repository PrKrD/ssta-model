"""Freeze observational evidence and re-run A03's read-only gates."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
import numpy as np
import xarray as xr
from a03 import checksum, read, save

from ssta_model import argo_potential_temperature as t
from ssta_model.analysis import spatial_temporal as st

D = Path("runs/a06")
A = Path("runs/a03/primary")
CFG = Path("configs/a06.toml")
PLAN = tomllib.loads(CFG.read_text())
RAW = Path(t.BASE) / "argo_fixed_layer_temperature.nc"
OBS = Path(a03.c.OBSERVATIONS)
MONTH = np.arange("2004-01", "2019-01", dtype="datetime64[M]")
B = np.arange(49, 109)
check = np.testing.assert_allclose


def freeze():
    f = Path("runs/a05c/completion.json")
    assert checksum(f) == PLAN["receipt"]
    seal = read(f)
    assert (
        seal["published"]
        == seal["verified_remote_main"]
        == PLAN["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    prior = f.with_name("declaration.json")
    assert checksum(prior) == seal["products"][str(prior)][0]
    inputs = read(prior)["inputs"]
    for k, (a, b) in seal["authorized_live_changes"].items():
        assert inputs[k] == a
        inputs[k] = b

    def add(k, v=None):
        v = v or checksum(k)
        assert inputs.setdefault(str(k), v) == v

    for k, v in seal["source"].items():
        add(k, v)
    for k, v in seal["products"].items():
        add(k, v[0])
    for k in [
        f,
        CFG,
        *Path("docs").glob("o0*.md"),
        *Path("docs").glob("a0[1-5]*.md"),
        *Path("docs").glob("v0[24]*.md"),
        Path("docs/scientific_data_retention_policy.md"),
    ]:
        add(k)
    add(t.SOURCE_T, "89e75f8e891cfca338e55b39633a6213071ff6be910caba62983e31e4af34481")
    add(t.SOURCE_S, "6189df73dfe6a39b6bd523ba361ebde2fd97f718381204738dc6009f44f3eaf4")
    for folder, product in [(t.O01, RAW), (t.DESTINATION, OBS)]:
        path = Path(folder) / "integrity.json"
        add(path)
        for k in [
            product,
            Path(folder) / "source_verification.json",
            Path(folder) / "acceptance_gate.json",
        ]:
            add(k, read(path)[str(k)])
    a03.verify(inputs)
    D.mkdir()
    save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main == remote before A06 additions",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"), flush=True)


def baseline():
    d, g, b, windows, m = a03.load()
    records = a03.gates(d, g, b, windows, m)
    with xr.open_dataset(RAW) as orig, xr.open_dataset(OBS) as obs:
        np.testing.assert_array_equal(obs.time.values.astype("datetime64[M]"), MONTH)
        np.testing.assert_array_equal(
            np.flatnonzero(obs.joint_support.values.ravel() == 1), d.cell
        )
        np.testing.assert_array_equal(obs.joint_support, orig.common_support)
        for name, expected in [
            ("H_effective", d.H_m),
            ("active_overlap_area", d.active_overlap_area),
        ]:
            check(
                obs[name].values.ravel()[d.cell.values],
                expected,
                atol=1e-10,
                rtol=1e-12,
            )
    for key, fields in [
        ("B", b),
        *((str(len(v["Argo"])), v) for v in windows.values()),
    ]:
        ref = read(A / f"{key}_Global.json")["primary"]["1"]["fields"]
        for name, x in fields.items():
            value = st.moments(x, st.weights(d.active_overlap_area.values))[0]
            check(value, ref[name]["variance"], atol=1e-12, rtol=0)
            records[key + "/" + name] = value
    save(D / "baseline.json", records)
    print("A03 B/L/Q gates passed", flush=True)


if __name__ == "__main__":
    freeze()
    baseline()
