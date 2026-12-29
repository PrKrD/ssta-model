"""Additional independent analytical checks for the pinned two-month qualification."""

import numpy as np
import xarray as xr

from ssta_model import b_case as b
from ssta_model.analysis.quadratic_temperature import quadratic_allocation
from ssta_model.monthly import PROCESSES, RHO_CP
from ssta_model.monthly_audit import SOURCE_NAME, audit_case, read


def verify(folder, r, i, previous, cb, ca, frozen):
    m = r.months[i]
    phase = "L_control" if r.control else "L0"
    execution = read(folder / "execution.json")
    if frozen["experiment"] == "E02a4-synthetic-v1":
        # The independent pre-admission adapter has no execution subrecord.
        r.grid.require_compatible(execution)
        assert execution["resolved_case"] == r.effective_case()
    else:
        assert (
            execution["masked_advection"]
            == frozen["execution"]["inputs"][r.h]["operator"]
        )
    assert execution["resolved_case"] == frozen["cases"][phase + "/" + r.h]
    assert execution["code_sha256"] == frozen["code"]
    assert execution["source_selection"] == r.item["circulation_selection"]
    assert execution.get("prescribed_source_identity") == (
        None if r.control else {"enabled": False, "synthetic": "zero anomaly"}
    )
    audit = audit_case(
        r.root,
        folder,
        phase,
        r.h,
        i,
        r.item,
        r.forcing_provider,
        previous,
        cb,
        ca,
        completed_states=True,
        months=r.months,
        configuration_path=b.CONFIG,
        frozen={b.CONFIG: b.CONFIG_SHA},
        code=frozen["code"],
    )
    d = r.data
    mask = d["active"]
    n = (58, 62)[i - 1]
    times = np.arange(n + 1) * 43200
    with (
        xr.open_dataset(folder / "states.nc") as ds,
        xr.open_dataset(folder / "tendencies.nc") as td,
    ):
        for obj in (ds, td):
            for axis in ("latitude", "longitude"):
                np.testing.assert_array_equal(obj[axis], d[axis])
        assert set(ds.data_vars) == {"temperature_anomaly"}
        t = ds.temperature_anomaly
        assert t.dims == ("time", "latitude", "longitude") and t.units == "K"
        assert (
            ds.attrs["month"] == str(m)
            and ds.attrs["days"] == 0.5
            and ds.attrs["accepted"] == 1
        )
        np.testing.assert_array_equal(ds.elapsed_seconds, times)
        np.testing.assert_array_equal(
            ds.time, m.astype("datetime64[s]") + times.astype("timedelta64[s]")
        )
        a = t.values
        assert np.isfinite(a[:, mask]).all() and np.isnan(a[:, ~mask]).all()
        np.testing.assert_array_equal(a[0], previous)
        assert np.any(a[-1, mask] != previous[mask])
        names = set(PROCESSES) | {
            "net_tendency",
            "numerical_residual",
            "native_cap_projection",
        }
        if not r.control:
            names.add(SOURCE_NAME)
        assert set(td.data_vars) == names
        for v in td.data_vars.values():
            assert (
                v.dims == ("latitude", "longitude")
                and v.units == "K/day"
                and v.dtype == np.float64
            )
            assert np.isfinite(v.values[mask]).all() and np.isnan(v.values[~mask]).all()
        np.testing.assert_array_equal(td.net_tendency, (a[-1] - previous) / (n / 2))
        for name in ("vertical_exchange", "horizontal_advection"):
            assert not td[name].values[mask & ~d["core"]].any()
        v = (d["area"] * d["H"])[mask]
        increments = np.stack([td[k].values[mask] for k in PROCESSES]) * n / 2
        work, change, error = quadratic_allocation(
            previous[mask],
            a[-1, mask],
            increments,
            td.numerical_residual.values[mask] * n / 2,
        )
        assert v @ work[2] < 0 and v @ change > 0
        if not r.control:
            assert v @ work[4] < 0
        assert np.isfinite(error).all()
        diffusion = td.horizontal_diffusion.values[mask] * v * RHO_CP * n / 2
        np.testing.assert_allclose(diffusion.sum(), 0, atol=1e5)
        y, x = np.indices(mask.shape)
        multiplier = i + (0 if r.h == "north" else 2)
        for actual, expected in zip(
            r.forcing_provider(i), [10 + x + y, 1 + y], strict=True
        ):
            np.testing.assert_array_equal(actual[mask], expected[mask] * multiplier)
        if r.control:
            # First cell away from cap: independent CN heat equation residual.
            g = r.s.geometry
            q = sum(r.forcing_provider(i))
            first = a[1]
            mid = g.reduce((previous + first) / 2, r.s.native_mass) / g.mass
            flux = g.expand(g.matrix @ mid) / d["area"] * RHO_CP
            residual = (
                (first - previous) * d["H"] * RHO_CP / 43200
                + r.s.gamma * (first + previous) / 2
                + flux
                - q
            )
            assert abs(residual[2, 5]) < 1e-6
        else:
            assert not td[SOURCE_NAME].values[mask].any()
            assert np.any(a[-1, mask] != ca[mask])
        assert audit["volume_mean_K"] == np.average(a[-1, mask], weights=v)
    monitor = read(folder / "monitor.json")
    pattern = (
        [("B", 43200)] if r.control else [("A", 21600), ("B", 43200), ("A", 21600)]
    )
    assert [(s["operator"], s["dt_seconds"]) for s in monitor] == pattern * n
    for s in read(folder / "solves.json"):
        assert (
            s["implicit_method"] == r.case.method
            and s["local_gamma_W_m2_K"] == r.case.gamma
            and s["cg_rtol"] == r.case.cg_rtol
        )
    if not r.control:
        advection = read(folder / "advection.json")
        assert [x["offset_seconds"] for x in advection] == list(
            range(0, n * 43200, 21600)
        )
        if i == 1:
            # First A starts from zero: no export, linear inflow sampled at 0 and dt.
            incoming = sum((ca[j, 2] + ca[j, 3]) / 2 for j in (2, 3))
            expected = -100 * 21600 * incoming * (21600 / (n * 43200)) / 2
            np.testing.assert_allclose(
                advection[0]["external_outward_K_m3"], expected, rtol=1e-12, atol=0
            )
        np.testing.assert_array_equal(
            np.ptp(a[:, 0 if r.h == "north" else -1], axis=1), 0
        )
    return audit
