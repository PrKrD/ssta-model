"""A03 offline declaration, authenticated replay gates and analysis."""

import argparse
import json
import resource
import shutil
import subprocess
import time
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis import ecco_comparison as q
from ssta_model.analysis import long_reference as l
from ssta_model.analysis import reference_cases as c
from ssta_model.data.prepare import checksum

BASE = Path("runs/a03")
L = Path(c.OUT) / "analysis"
Q = Path("runs/scientific_analysis/v04q3/final")
GRID = Path(c.O02) / "common_grid_model.nc"
OVER = Path(c.O01) / "native_overlap_geometry.nc"
ROOT = Path(".")


def read(path):
    return json.loads(path.read_bytes())


def save(path, data):
    with path.open("x") as f:
        json.dump(
            data,
            f,
            allow_nan=False,
            default=lambda v: v.tolist(),
            separators=(",", ":"),
        )


def verify(inputs):
    for k, v in inputs.items():
        if checksum(k) != v:
            raise ValueError(k)


def freeze():
    if shutil.disk_usage(".").free < 22e9:
        raise ValueError("Insufficient space")
    cfg = Path("configs/a03.toml")
    plan = tomllib.loads(cfg.read_text())
    assert (
        subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
        == plan["base"]
    )
    closure = Path("runs/a02c/completion.json")
    assert (
        checksum(closure)
        == "9386b839eeec4c7721901f67e636a04133fe05cb89f739530cc145a48bc2c429"
    )
    previous = read(closure)
    declaration = Path("runs/a02c/pair/declaration.json")
    assert checksum(declaration) == previous["products"][str(declaration)][0]
    inputs = read(declaration)["inputs"]
    for k, (old, new) in previous["authorized_live_changes"].items():
        assert inputs[k] == old
        inputs[k] = new
    inputs.update({k: v[0] for k, v in previous["products"].items()})
    verify(inputs)
    for k in [
        Q / "matched.nc",
        Q / "states.json",
        OVER,
        GRID,
        Path(c.OBSERVATIONS),
        L / "L0_common.nc",
        L / "L_control_common.nc",
    ]:
        assert str(k) in inputs
    for f in [
        closure,
        cfg,
        *Path("configs").glob("o0*.toml"),
        *Path("src/ssta_model/analysis").glob("*.py"),
    ]:
        inputs[str(f)] = checksum(f)
    BASE.mkdir()
    save(
        BASE / "declaration.json",
        dict(plan=plan, inputs=inputs, free=shutil.disk_usage(".").free),
    )
    print("Frozen", checksum(BASE / "declaration.json"), flush=True)


def load():
    geometry, _ = c.context(ROOT, "observations")
    _, cells, a, g, _, _ = geometry
    g = l.groups_with_fronts(ROOT, g)
    d = xr.load_dataset(GRID)
    np.testing.assert_array_equal(d.cell, cells)
    b = {}
    for k in ["B0", "B_control"]:
        b[k] = c.resolve(ROOT, k, geometry, native=True)[0]
    b["Argo"] = l.observation_context(ROOT, c.DATES[:-1].astype("datetime64[M]"), cells)
    z = {}
    for k in ["L0", "L_control"]:
        with xr.open_dataset(L / (k + "_common.nc")) as ds:
            np.testing.assert_array_equal(ds.cell, cells)
            np.testing.assert_array_equal(
                ds.endpoint_time.values, (l.MONTHS + 1).astype("datetime64[ns]")
            )
            if "forcing_month" in ds.coords:
                np.testing.assert_array_equal(
                    ds.forcing_month.values, l.MONTHS[1:].astype("datetime64[ns]")
                )
            z[k] = ds.temperature_anomaly.values
    windows = {}
    for label, t in l.observed_windows().items():
        if label.startswith("Argo"):
            windows[label] = {k: v[l.chosen_indices(t)] for k, v in z.items()} | {
                "Argo": l.observation_context(ROOT, t, cells)
            }
    m = xr.load_dataset(Q / "matched.nc")
    np.testing.assert_array_equal(m.boundary, c.DATES)
    np.testing.assert_array_equal(m.month, c.DATES[:-1])
    np.testing.assert_array_equal(m.cell, cells[m.original_index.values])
    with xr.open_dataset(c.OBSERVATIONS) as obs:
        ix = np.searchsorted(
            obs.time.values.astype("datetime64[M]"),
            c.DATES[:-1].astype("datetime64[M]"),
        )
        np.testing.assert_array_equal(
            m.Argo, obs.theta_candidate.values.reshape(180, -1)[ix][:, m.cell.values]
        )
    np.testing.assert_allclose(
        q.prime(m.Argo.values, q.ALL),
        q.prime(b["Argo"][:, m.original_index.values], q.ALL),
        rtol=0,
        atol=1e-12,
    )
    np.testing.assert_array_equal(
        m.whole, m.cell.values[m.complete.values.astype(bool)]
    )
    for k in ["L0", "L_control"]:
        np.testing.assert_array_equal(
            m[k].values[1:],
            z[k][l.chosen_indices(c.DATES[:-1].astype("datetime64[M]"))][
                :, np.searchsorted(cells, m.whole.values)
            ],
        )
    return d, g, b, windows, m


def gates(d, g, b, windows, m):
    records = {}
    saved = read(Q / "states.json")
    for key, v, whole in q.views(m):
        actual = q.states(v, whole)
        row = {}
        for name in actual["local"]["states"]:
            x, y = [
                actual[k]["states"][name]["variance"] for k in ("local", "regional")
            ]
            for k, t in zip(["local", "regional"], [x, y], strict=True):
                np.testing.assert_allclose(
                    t, saved[key][k]["states"][name]["variance"], atol=1e-12, rtol=0
                )
            row[name] = [x, y, x - y]
        records[key] = row
    v = records["fractional_reference"]
    assert abs(v["B_mean"][0] / v["Argo"][0] - 0.218) < 0.0005
    assert abs(v["B_mean"][1] / v["Argo"][1] - 0.805) < 0.0005
    for key, r in [("B_mean", 0.054), ("E_mean", 0.15)]:
        assert abs(v[key][2] / v["Argo"][2] - r) < 0.001
    for label, fields in windows.items():
        for name, x in fields.items():
            for detrend in [False, True]:
                mode = "linear_detrended" if detrend else "primary_mean_removed"
                path = L / "spectra" / label / (name + "_" + mode + ".json")
                assert str(path) in read(BASE / "declaration.json")["inputs"]
                old = read(path)["result"]
                np.testing.assert_array_equal(
                    old["labels"], l.observed_windows()[label].astype(str)
                )
                for group in ["Global", "H_ge150", "H_lt50", "H_50_150"]:
                    use = g[group]
                    res = l.spectral_summary(
                        x[:, use], d.active_overlap_area.values[use], detrend
                    )[0]
                    for band, entry in res["bands"].items():
                        for k in [
                            "local_band_variance_K2",
                            "regional_band_variance_K2",
                            "bin_count",
                        ]:
                            np.testing.assert_allclose(
                                entry[k],
                                old["results"][group]["bands"][band][k],
                                atol=1e-12,
                                rtol=0,
                            )
                    records["/".join([label, name, mode, group])] = res["bands"]
    compact = c.resolve(ROOT, "B0", c.context(ROOT, "observations")[0])[0]
    np.testing.assert_array_equal(compact, b["B0"])
    records["B0"] = np.average(compact.var(0), weights=d.active_overlap_area.values)
    assert round(records["B0"], 6) == 0.042920
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage")
    stage = parser.parse_args().stage
    if not __debug__ or not stage.isidentifier():
        raise ValueError("Use assertions and fresh simple stage name")
    start = time.perf_counter()
    if stage == "freeze":
        freeze()
        return
    inputs = read(BASE / "declaration.json")["inputs"]
    verify(inputs)
    out = BASE / stage
    out.mkdir()
    args = load()
    save(out / "gates.json", gates(*args))
    if not stage.startswith("gate"):
        from ssta_model.analysis.spatial_temporal import analyse

        analyse(*args, OVER, out, save)
    verify(inputs)
    save(
        out / "receipt.json",
        dict(
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(f): checksum(f) for f in out.rglob("*") if f.is_file()},
            inputs=len(inputs),
            declaration=checksum(BASE / "declaration.json"),
            script=checksum(__file__),
        ),
    )


if __name__ == "__main__":
    main()
