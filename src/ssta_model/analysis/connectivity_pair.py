"""One bounded A02c pair using the production B0 runner, never historical output paths."""

import json
import os
import resource
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model import prescribed_subsurface_experiment as b
from ssta_model.analysis import reference_cases as cases
from ssta_model.core.preview import MonthlyInflow
from ssta_model.data.prepare import checksum

B = cases.BROOT
OUT = Path("runs/a02c")
A = Path("runs/a02/sealed")
Q = Path("runs/scientific_analysis/v04q3/final/matched.nc")
MONTHS = b.MONTHS[1:].astype(str)


def read(path):
    return json.loads(path.read_bytes())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, allow_nan=False, default=lambda v: v.item())


def errors(d):
    return dict(maximum=abs(d).max(), rms=np.sqrt(np.mean(d * d)), signed=d.mean())


def field(path):
    with xr.open_dataset(path) as ds:
        return ds.temperature_anomaly.values.reshape(-1, 141, 720)[-1].copy()


def compare(folder, original, active):
    ledger = {}
    for name in ["states", "tendencies"]:
        with (
            xr.open_dataset(folder / (name + ".nc")) as d,
            xr.open_dataset(original / (name + ".nc")) as ref,
        ):
            assert set(d.variables) == set(ref.variables)
            for k in d.variables:
                np.testing.assert_array_equal(d[k].values, ref[k].values, err_msg=k)
                if k in d.data_vars:
                    diff = (d[k].values - ref[k].values)[..., active]
                    ledger[k] = errors(diff)
                    if name == "states":
                        ledger["endpoint"] = errors(diff[-1])
                        ledger["samples"] = len(diff)
                        ledger["date"] = str(d.time.values[-1])
    for name in ["budget", "physical_exchange", "heat_content"]:
        assert read(folder / (name + ".json")) == read(original / (name + ".json")), (
            name
        )
    return ledger


def sample(folder, initial):
    with xr.open_dataset(folder / "states.nc") as d:
        t = d.elapsed_seconds.values
        x = d.temperature_anomaly.values
        if t[0] > 0:
            x = np.concatenate([initial[None], x])
            t = np.r_[0.0, t]
        np.testing.assert_array_equal(x[0], initial)
        return x, np.average((x[:-1] + x[1:]) / 2, axis=0, weights=np.diff(t))


def common(grids, states, control, faces):
    old, new = grids
    g = (MonthlyInflow(old, control, control).after,)
    t, u = [v.ravel()[old.active] for v in states]
    traces = [
        grid.reconstructed_faces(v, g) for grid, v in [(old, t), (new, t), (new, u)]
    ]
    q, r, s = traces
    assert np.isin(np.flatnonzero(q != r), faces).all()
    rates = [grid.rhs(v, g)[0].copy() for grid, v in [(old, t), (new, t), (new, u)]]
    direct = rates[1] - rates[0]
    response = rates[2] - rates[1]
    work = old.flux[faces] * (r - q)[faces] * (t[old.right[faces]] - t[old.left[faces]])
    return dict(
        direct_trace_K=(r - q)[faces].tolist(),
        response_trace_K=(s - r)[faces].tolist(),
        direct_work=work.tolist(),
        direct_rate=errors(direct),
        response_rate=errors(response),
        total_rate=errors(rates[2] - rates[0]),
    )


def pair(context, item, old, forcing, source, folder):
    active = item["data"]["active"]
    volume = (item["data"]["area"] * item["data"]["H"])[active]
    faces = np.array([p["face"] for p in read(A / "geometry.json")["paths"]])
    grids = [old, item["grid"]]
    modes = ["legacy", "corrected"]
    runners = [
        b.MonthlyRunner(
            Path("."),
            context,
            dict(item, grid=g),
            "north",
            days=0.5,
            configuration_path=b.CONFIG,
            forcing_provider=forcing,
            months=b.MONTHS,
            prescribed_source_provider=source,
        )
        for g in grids
    ]
    for name, r, g in zip(modes, runners, grids, strict=True):
        assert r.grid.operator_identity() == g.operator_identity()
        (folder / name).mkdir()
    previous = field(B / "initial_north.nc")
    assert np.all(previous[active] == 0)
    states = [previous.copy(), previous.copy()]
    start = time.perf_counter()
    for i, m in enumerate(MONTHS, 1):
        assert shutil.disk_usage(folder).free > 21e9
        following = field(B / "control/north" / m / "states.nc")
        record = dict(month=m)
        originals = B / "B0/north" / m
        for j, (mode, runner) in enumerate(zip(modes, runners, strict=True)):
            # One transient production serialization. Keep failed attempts intact.
            scratch = Path(tempfile.mkdtemp(dir=folder, prefix=mode + m))
            case = scratch / "month"
            state = runner.month(
                i, states[j], previous, following, case, completed_states=i in (1, 13)
            )
            info = b.case_summary(case)
            execution = read(case / "execution.json")
            historic = read(originals / "execution.json")
            for key in historic.keys() - {"code_sha256"}:
                assert execution[key] == historic[key], key
            if j == 0:
                record["reproduction"] = compare(case, originals, active)
            x, mean = sample(case, states[j])
            np.testing.assert_array_equal(x[-1], state)
            with xr.open_dataset(case / "tendencies.nc") as ds:
                rates = {k: ds[k].values[active] for k in ds.data_vars}
            if not j:
                reference = x[:, active]
                legacy_rates = rates
            else:
                record["saved"] = [errors(d) for d in (x[:, active] - reference)]
                record["process_K_day"] = {
                    k: errors(rates[k] - v) for k, v in legacy_rates.items()
                }
                for k in [
                    "atmospheric_forcing",
                    "ekman_mean_gradient",
                    "incoming_subsurface_heating",
                ]:
                    assert (
                        info["budget"][k + "_J"] == record["legacy"]["budget"][k + "_J"]
                    )
            dest = folder / mode
            np.savez_compressed(
                dest / (m + ".npz"),
                endpoint=state[active],
                mean=mean[active],
                **({"dense": x[:, active]} if i in (1, 13) else {}),
            )
            info.pop("path")
            info["exchange"] = read(case / "physical_exchange.json")
            info["half_square"] = 0.5 * volume @ (state[active] ** 2)
            info["execution_sha256"] = checksum(case / "execution.json")
            record[mode] = info
            states[j] = state
            shutil.rmtree(scratch)
        previous = following
        record["common"] = common(grids, states, following, faces)
        record["seconds"] = time.perf_counter() - start
        record["rss"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        save(folder / (m + ".json"), record)
        print(m, record["seconds"], flush=True)


def resources():
    assert all(
        os.environ.get(k) == "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    )
    assert shutil.disk_usage(".").free > 23e9 and __debug__
