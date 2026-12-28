"""Read-only replay using the sealed G2 tree, not today's corrected faces."""

import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model import transport_representativeness as t
from ssta_model.analysis.observed_heat_budget import (
    align_monthly,
    strict_apply,
    weighted_moments,
)
from ssta_model.analysis.transport_representativeness import (
    covariance_matrix,
    trapezoid,
)
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.observed_budget_diagnosis import observation_data
from ssta_model.prescribed_subsurface_experiment import SOURCE_NAME

root = Path(".")
g, g2, out = Path(t.PRIOR), Path(t.DESTINATION), Path("runs/a08")


def read(p):
    return json.loads(p.read_bytes())


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-14)


def rms(x, d, w):
    return weighted_moments(x, d, w)["RMS_K_day"]


def observed():
    geom, cells, w, groups, W, R, P, complete, _, theta, _, time, bounds, d, left = (
        observation_data(root)
    )
    m = xr.open_dataset(g / "mapped_observed_terms.nc")
    f = xr.open_dataset(g / "atmospheric_tendencies.nc")
    z = xr.open_dataset(g / "residual_products.nc")
    o = xr.open_dataset(g2 / "observed_omission_fields.nc")
    mask = z.primary_support.values.astype(bool)
    assert mask.sum() == 18513 and len(d) == 179
    for ds in [m, f, z, o]:
        np.testing.assert_array_equal(ds.cell.values, cells)
    for a, b in [
        (m.time, time),
        (m.time_bounds, bounds),
        (z.time_bounds, np.column_stack([time[:-1], time[1:]])),
        (z.interval, time[:-1] + np.diff(time) / 2),
        (o.interval, z.interval),
        (o.primary_support, mask),
    ]:
        np.testing.assert_array_equal(a, b)
    check(z.interval_days, d)
    check(o.interval_days, d)
    check(theta, m.temperature)
    check((theta[1:] + theta[:-1]) / 2, z.midpoint_temperature)
    base = np.load("runs/a03/primary/B_Global_0.npz")
    check(base["area"], w)
    check(base["H"] * w, np.asarray(W.sum(1)).ravel())
    x = strict_apply(P, theta)
    x[:, ~complete] = np.nan
    maximum = 0.0
    for start in range(0, len(theta), 15):
        block = slice(start, start + 15)
        replay, error = t.projected_snapshot(root, geom, R, x[block])
        maximum = max(maximum, error)
        for key in ["advection", "exchange", "diffusion"]:
            check(replay[key], m[key].values[block])
    assert maximum < 1e-10
    print("all historical snapshots reproduced", maximum)
    back = strict_apply(R, x)
    check(back, m.mapping_roundtrip_temperature)
    valid = np.isfinite(back).all(0)
    proof = read(g / "mapping_verification.json")
    check(
        rms((back - theta)[:, valid], np.ones(180), w[valid]),
        proof["roundtrip"]["RMS_K"],
    )
    data = {}
    for k in ["advection", "exchange", "diffusion"]:
        v = m[k].values
        err = v - m[k + "_mapping_sensitivity"].values
        keep = np.isfinite(err).all(0)
        check(
            rms(err[:, keep], np.ones(180), w[keep]),
            proof["operator_mapping_sensitivity"][k]["RMS_difference_K_day"],
        )
        data[k] = trapezoid(v, d)
    data["gamma"] = trapezoid(
        strict_apply(
            R, -x * 86400 * 16.072239642825945 / (1025 * 3990 * geom["depth"])
        ),
        d,
    )
    del x, back
    for k in ["raw_turbulent", "raw_ekman"]:
        data[k] = align_monthly(f[k].values, left)
    for k, v in data.items():
        check(v[:, mask], z["term_" + k].values[:, mask])
    y = np.diff(theta, axis=0) / d[:, None]
    check(y, z.observed_tendency)
    r = y - sum(data.values())
    check(r[:, mask], z.B.values[:, mask])
    a, e = data["advection"], data["exchange"]
    check((r + a)[:, mask], o.without_advection.values[:, mask])
    check((r + a + e)[:, mask], o.without_paired.values[:, mask])
    data.update(residual=r, observed_total=y)
    ref = read(g2 / "observed_covariance_diagnosis.json")["budgets"]["B"]
    for name, q in ref.items():
        i = groups[name] & mask
        assert i.sum() == q["footprints"]
        c = read(g / "covariance.json")["B"][name]
        check(
            covariance_matrix(np.stack([data[k][:, i] for k in c["labels"]]), d, w[i]),
            c["covariance_K2_day2"],
        )
        check(
            covariance_matrix(
                np.stack([v[:, i] for v in [y, a, e, y - r - a - e, r]]), d, w[i]
            ),
            q["signed_covariance_K2_day2"],
        )
        for k, v in data.items():
            key = {"observed_total": "observed", "residual": "residual_B"}.get(k, k)
            check(
                rms(v[:, i], d, w[i]),
                read(g / "term_statistics.json")[key][name]["RMS_K_day"],
            )
        for j, b in enumerate(read(g / "five_year_blocks.json")["B"][name].values()):
            s = slice(60 * j, 60 * j + 59)
            check(rms(r[s, i], d[s], w[i]), b["RMS_K_day"])
    print(
        "G and G2 matched", len(ref), mask.sum(), d.sum(), rms(r[:, mask], d, w[mask])
    )


def control(case):
    geom, cells, w, groups, W, R = t.common_geometry(root)
    folder = "runs/scientific_analysis/" + t.CASES[case]
    full, paths = t.load_states(root, folder, case, geom)
    for h, j in [("north", 0), ("south", 101520)]:
        with xr.open_dataset(root / folder / f"initial_{h}.nc") as z:
            check(full[0, j : j + 101520], z.temperature_anomaly.values.ravel())
    d = np.diff(
        np.arange("2008-02", "2013-03", dtype="datetime64[M]").astype("datetime64[D]")
    ) / np.timedelta64(1, "D")
    mask = xr.open_dataset(g / "residual_products.nc").primary_support.values.astype(
        bool
    )
    P, covered, _ = t.lift_operator(W, geom["area"] * geom["depth"])
    common = strict_apply(R, full)
    lift = strict_apply(P, common)
    lift[:, ~covered] = np.nan
    ref = read(g2 / "perfect_model_statistics.json")[case]

    def gate(key, v, days=d):
        value = rms(v[:, mask], days, w[mask])
        check(value, ref[key]["Global"]["RMS"])
        print(case, key, value)

    gate(
        "primary_temperature_roundtrip",
        strict_apply(R, lift)[1:] - common[1:],
        np.ones(60),
    )
    labels = [*PROCESSES, SOURCE_NAME, "numerical_residual"]
    actual = {k: [] for k in labels}
    for i in range(60):
        parts = []
        for h in ["north", "south"]:
            with xr.open_dataset(root / paths[h][i] / "tendencies.nc") as z:
                parts.append(np.stack([z[k].values.ravel() for k in labels]))
        rates = np.concatenate(parts, axis=1)
        assert (
            np.max(abs((full[i + 1] - full[i] - d[i] * rates.sum(0))[geom["active"]]))
            < 3e-13
        )
        for k, v in zip(labels, strict_apply(R, rates), strict=True):
            actual[k].append(v)
    actual = {k: np.array(v) for k, v in actual.items()}
    y = np.diff(common, axis=0) / d[:, None]
    check(y[:, mask], sum(actual.values())[:, mask])
    source = (
        actual["atmospheric_heating"] + actual["ekman_heating"] + actual[SOURCE_NAME]
    )
    output = {
        "days": d,
        "actual_A": actual["horizontal_advection"][:, mask],
        "actual_E": actual["vertical_exchange"][:, mask],
    }
    for name, x in [("native", full), ("primary", lift)]:
        snap, error = t.projected_snapshot(root, geom, R, x)
        assert error < 1e-10
        if name == "native":
            native = snap["advection"]
        else:
            gate(
                "primary_snapshot_advection",
                snap["advection"][1:] - native[1:],
                np.ones(60),
            )
        v = {k: trapezoid(a, d) for k, a in snap.items()}
        residual = y - source - sum(v.values())
        gate(name + "_artificial_budget_residual", residual)
        gate(
            name + "_temporal_total_advection",
            v["advection"] - actual["horizontal_advection"],
        )
        for k, a in zip("RAE", [residual, v["advection"], v["exchange"]], strict=True):
            output[name + "_" + k] = a[:, mask]
    with (out / (case + ".npz")).open("xb") as file:
        np.savez_compressed(file, **output)


if __name__ == "__main__":
    assert "execution_sources/perfect_model_recovery_1/" in t.__file__
    if sys.argv[1] == "observed":
        observed()
    else:
        control(sys.argv[1])
