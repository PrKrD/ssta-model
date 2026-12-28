"""Authenticated A/B/C/D/O gates and read-only endpoint checks."""

import sys
from pathlib import Path

import numpy as np
import xarray as xr
from a09 import EXCHANGE, OBS, RAW, A, B, C, D, checksum, read, save

from ssta_model.analysis.donor_work import exchange, same
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.subsurface_anomaly_diagnosis import load_geometry

MONTH = np.arange("2008-02", "2013-02", dtype="datetime64[M]")
SOURCE = B / "model_grid_subsurface_source.nc"


def inputs():
    assert (
        checksum(D / "declaration.json")
        == "7f313702d2aa6e2eb8289eb265a3e1d1eccd8248e999559a917760a3b367a4df"
    )
    a = xr.load_dataset(A / "subsurface_anomalies.nc")
    x, p, g = load_geometry(Path("."))
    with xr.open_dataset(OBS) as z:
        np.testing.assert_array_equal(a.time, z.time)
        d = np.diff(z.time_bounds.values, axis=1).ravel() / np.timedelta64(1, "D")
    for k in ["area", "volume", "incoming", "depth", "rate"]:
        same(x[k], a[k].values)
    np.testing.assert_array_equal(a.cell, x["cells"])
    b = a.base_incoming_anomaly.values
    ok = np.isfinite(b).all(0) & (x["incoming"] > 0) & np.isfinite(x["layer"]).all(0)
    return a, x, p, g, d, ok


def fields():
    return {
        case: xr.load_dataset(folder / "response" / (case + "_common_grid.nc"))
        for folder, names in [(B, ["B0", "B1"]), (RAW, ["D0", "D1"])]
        for case in names
    }


def gates():
    a, x, p, g, d, ok = inputs()
    q = read(A / "coverage_verified.json")["incoming_common"]["Global"]
    assert ok.sum() == q["retained_footprints"] == 19177
    same(x["incoming"][ok].sum(), q["covered_incoming_m3_s"])
    o = read(EXCHANGE / "comparison_metrics.json")
    t = x["layer"]
    b = a.base_incoming_anomaly.values
    k = x["rate"] * 86400
    with xr.open_dataset(EXCHANGE / "stratification_thermal.nc") as z:
        np.testing.assert_array_equal(z.cell, x["cells"][ok])
        same(z.zero_base_tendency.values, -t[:, ok] * k[ok])
        same(z.observed_base_tendency.values, (b[:, ok] - t[:, ok]) * k[ok])
    deep = x["depth"] >= 150
    for name, i in [
        ("all", ok),
        ("deep", ok & deep),
        ("deep_rapid_7d", ok & deep & (k > 1 / 7)),
    ]:
        for label, w in [("area", x["area"]), ("upward_transport", x["incoming"])]:
            v = exchange(t[:, i], b[:, i], k[i], d, w[i])
            ref = o["fixed_E3_footprint"][name]
            assert i.sum() == ref["cells"]
            for key, tag in [("zero", "0"), ("observed_base", "B")]:
                target = ref[key][label]
                same(v["rms" + tag], target["rms_K_day"])
                same(v["cov" + tag], target["layer_covariance_K2_day"])
            same(
                v["reinforce"],
                ref["observed_base"][label]["reinforcing_weighted_fraction"],
            )
            print(
                name,
                label,
                *[v[j] for j in ["rms0", "rmsB", "cov0", "covB", "reinforce"]],
            )
    source = xr.load_dataset(SOURCE)
    np.testing.assert_array_equal(source.time.values.astype("datetime64[M]"), MONTH)
    active = g["active"]
    np.testing.assert_array_equal(np.isfinite(source.applied_incoming.values), active)
    same(source.applied_incoming.values[active], g["incoming"][active])
    for key, tag in [
        ("observed", "positive_incoming_observed_Sv"),
        ("applied", "positive_incoming_applied_Sv"),
        ("fallback", "fallback_incoming_Sv"),
    ]:
        same(
            source[key + "_incoming"].values[active].sum() / 1e6,
            o["V04B_applied_source"][tag],
        )
    ref = read(RAW / "response/statistics.json")
    _, cells, w, groups, _, _ = common_geometry(Path("."))
    values = {"Argo_A": t[49:109]}
    for case, z in fields().items():
        np.testing.assert_array_equal(z.cell, cells)
        np.testing.assert_array_equal(
            z.time.values, (MONTH + 1).astype("datetime64[ns]")
        )
        values[case] = z.temperature_anomaly.values
    records = {}
    for case, v in values.items():
        records[case] = {}
        for name, i in groups.items():
            value = np.average(v[:, i].var(0), weights=w[i])
            same(value, ref[case][name]["area_mean_local_variance_K2"])
            if case in ["B0", "B1", "Argo_A"]:
                same(
                    value,
                    read(B / "response/statistics.json")[case][name][
                        "area_mean_local_variance_K2"
                    ],
                )
            records[case][name] = value
    for name, target in [("Global", 24.58), ("H_ge150", 77.40)]:
        gain = 100 * (records["B1"][name] / records["B0"][name] - 1)
        assert abs(gain - target) < 0.01
        print(name, gain)
    score = read(C / "comparison_summary.json")["metrics"]

    def loss(key):
        return score[key]["Global"]["tendency_MSE_K2_day2"]

    improvement = 1 - loss("M_constrained") / loss("Z")
    assert abs(improvement - 0.1378) < 0.0001
    save(
        D / "baseline.json",
        dict(
            variance=records,
            C_gain=improvement,
            coverage=o["V04B_applied_source"],
            O=o["fixed_E3_footprint"],
        ),
    )


def native(bench):
    geom, cells, w, groups, W, op = common_geometry(Path("."))
    z = xr.load_dataset(SOURCE)
    digest = checksum(SOURCE)
    active = geom["active"]
    count = 2 if bench else 60
    models = fields()
    for folder, prefix in [(B, "B"), (RAW, "D")]:
        for h in ["north", "south"]:
            with xr.open_dataset(folder / f"initial_{h}.nc") as initial:
                assert np.datetime64(initial.attrs["time"]) == MONTH[0].astype(
                    "datetime64[ns]"
                )
                val = initial.temperature_anomaly.values
                assert (val[np.isfinite(val)] == 0).all()
        for i, m in enumerate(MONTH[:count]):
            base = []
            for h in ["north", "south"]:
                q = [
                    read(folder / (prefix + str(j)) / h / str(m) / "execution.json")
                    for j in [0, 1]
                ]
                for key in ["forcing_identity", "geometry_identity", "boundary"]:
                    assert q[0][key] == q[1][key]
                for j, u in enumerate(q):
                    assert u["month"] == str(m) and not u["control"]
                    identity = u["prescribed_source_identity"]
                    assert identity["source_sha256"] == digest and identity[
                        "enabled"
                    ] == bool(j)
                base.append(q)
            for j in [0, 1]:
                key = prefix + str(j)
                state = []
                rates = []
                for h in ["north", "south"]:
                    p = folder / key / h / str(m)
                    with xr.open_dataset(p / "states.nc") as f:
                        assert f.time.values[-1] == (m + 1).astype("datetime64[ns]")
                        state.append(f.temperature_anomaly.values[-1].ravel())
                    with xr.open_dataset(p / "tendencies.nc") as f:
                        assert np.datetime64(f.attrs["interval_start"]) == m.astype(
                            "datetime64[D]"
                        )
                        rates.append(f.incoming_subsurface_heating.values.ravel())
                same(
                    op @ np.concatenate(state),
                    models[key].temperature_anomaly.values[i],
                )
                same(
                    np.concatenate(rates)[active],
                    z.prescribed_tendency.values[i, active] * 86400 * j,
                )
        print(prefix, count, "source and endpoints passed")


if __name__ == "__main__":
    if sys.argv[1] == "gates":
        gates()
    else:
        native(sys.argv[1] == "bench")
