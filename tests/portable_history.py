"""Two real calendar months, no archived data or historical experiment destination."""

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model import b_case as b
from ssta_model.accepted_history import (
    AcceptedHistory,
    atomic_json,
    exclusive_writer,
    file_records,
    recover_or_compute,
)
from ssta_model.analysis.quadratic_temperature import quadratic_allocation
from ssta_model.boundary_consistency import code_records
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import AnnualForcing
from ssta_model.fixed_layer_baseline import PROCESSES, RHO_CP, MonthlyRunner
from ssta_model.long_historical_reference import (
    REQUIRED,
    audit_case,
    endpoint,
    monthly_contract,
)
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange
from ssta_model.prescribed_subsurface_experiment import SOURCE_NAME

ROOT = Path(__file__).resolve().parents[1]
MONTHS = np.arange("2008-01", "2008-04", dtype="datetime64[M]")
ORDER = [
    f"{phase}/{h}/{m}"
    for m in MONTHS[1:]
    for h in ("north", "south")
    for phase in ("L_control", "L0")
]


def read(path):
    return json.loads(path.read_bytes())


def inputs(h, kernel):
    north = h == "north"
    y, x = np.indices((6, 12))
    area = 1e8 * (1 + (x + y) / 100)
    depth = 50.0 + x + 2 * y
    active = np.ones(area.shape, bool)
    active[5 if north else 0, 0] = False
    core = np.zeros_like(active)
    core[2:4, 3:9] = True
    lat = (90.0 if north else -85.0) - np.arange(6)
    lon = np.arange(12) * 30.0
    east = np.zeros_like(area)
    east[2:4, 2:9] = 100.0
    east[2, 5] = 200.0
    south = np.zeros_like(area)
    grid = MaskedMUSCL(
        area * depth, core, east, south, kernel=kernel, connectivity=WetFaces(active)
    )
    exchange = paired_exchange(grid, area, depth)
    np.testing.assert_array_equal(grid.divergence, [0, 0, 100, -100, 0, 0] + [0] * 6)
    d = dict(
        area=area,
        H=depth,
        latitude=lat,
        longitude=lon,
        active=active,
        core=core,
        east=east,
        south=south,
    )
    item = dict(
        data=d,
        geometry=build_diffusion(lat, lon, area, depth, active, 1.0),
        grid=grid,
        exchange=exchange,
        circulation_selection=dict(source="synthetic", support="wet-core"),
    )
    pcs = np.zeros((3, 24))
    pcs[:, 0] = [np.nan, 1.0, 2.0] if north else [np.nan, 3.0, 4.0]
    maps = np.zeros((24, 6, 12))
    ek = maps.copy()
    maps[0] = 10 + x + y
    ek[0] = 1 + y
    maps[:, ~active] = ek[:, ~active] = np.nan
    f = AnnualForcing(
        pcs,
        maps,
        ek,
        dict(
            synthetic=True,
            hemisphere=h,
            months=MONTHS.astype(str).tolist(),
            arrays=list(map(b.fingerprint, (pcs, maps, ek))),
        ),
    )
    return item, f


class Zero:
    enabled = False
    identity = {"enabled": False, "synthetic": "zero anomaly"}

    def __init__(self, active):
        self.active = active

    def __call__(self, i):
        if i not in (1, 2):
            raise ValueError("Invalid donor interval")
        return {SOURCE_NAME: np.where(self.active, 0.0, np.nan)}


def resolve(phase, h, backend, days):
    # Reuse frozen numerical settings, never request a short historical B case.
    c = b.resolve(ROOT, phase, h, days, backend)
    return replace(
        c,
        phase="synthetic-" + phase,
        clock="Feb-Mar 2008 synthetic",
        forcing="synthetic Annual24",
        circulation="synthetic/wet-core",
    )


class Portable(MonthlyRunner):
    """Only substitute labelled inputs, clock and sample sites, not month()."""

    def effective_case(self):
        return dict(super().effective_case(), member=self.context["member"])

    def _locations(self):
        return [dict(name="source", row=2, column=5)]

    def _resolved(self, phase, backend):
        assert self.configuration_path == b.CONFIG and self.days in (0.5, 0.25)
        np.testing.assert_array_equal(self.months, MONTHS)
        return resolve(phase, self.h, backend, self.days)

    def _check_forcing(self):
        if (
            b.input_manifest(self.item, self.forcing_provider, self.h)
            != self.context["inputs"]
        ):
            raise ValueError("Changed prepared inputs")


def runners(native=None, member="one", days=0.5):
    kernel = load_kernel(native)[0] if native else None
    result = {}
    for h in ("north", "south"):
        item, f = inputs(h, kernel)
        context = {"member": member, "inputs": b.input_manifest(item, f, h)}
        for phase in ("L_control", "L0"):
            control = phase == "L_control"
            c = resolve(
                "control" if control else "B0", h, "native" if native else "numpy", days
            )
            result[phase, h] = Portable(
                ROOT,
                context,
                item,
                h,
                control=control,
                days=c.days,
                configuration_path=b.CONFIG,
                forcing_provider=f,
                months=MONTHS,
                prescribed_source_provider=None
                if control
                else Zero(item["data"]["active"]),
                b_case=c,
            )
    return result


def verify(folder, r, i, previous, cb, ca, frozen):
    m = MONTHS[i]
    phase = "L_control" if r.control else "L0"
    execution = read(folder / "execution.json")
    r.grid.require_compatible(execution)
    assert (
        execution["resolved_case"]
        == r.effective_case()
        == frozen["cases"][phase + "/" + r.h]
    )
    assert execution["code_sha256"] == frozen["code"]
    assert execution["source_selection"] == r.item["circulation_selection"]
    assert execution.get("prescribed_source_identity") == (
        None if r.control else Zero.identity
    )
    audit = audit_case(
        ROOT,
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
        months=MONTHS,
        configuration_path=b.CONFIG,
        frozen={**frozen["code"], b.CONFIG: b.CONFIG_SHA},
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


def journal(root, rs, member):
    out = root / "output"
    identity = dict(
        adapter=checksum(Path(__file__)),
        experiment="E02a4-synthetic-v1",
        member=member,
        code=code_records(ROOT),
        cases={p + "/" + h: r.effective_case() for (p, h), r in rs.items()},
    )
    return AcceptedHistory(
        root, out, identity, ORDER, monthly_contract(root, out, MONTHS, [])
    )


def run(root, member="one", native=None, hook=lambda *args: None):
    out = root / "output"
    with exclusive_writer(out):
        rs = runners(native, member)
        history = journal(root, rs, member)
        manifest = out / "inputs.json"
        started = (out / "committed").exists() or (out / "accepted").exists()
        if not started and not manifest.exists():
            atomic_json(manifest, history.identity)
        assert read(manifest) == history.identity
        for h in ("north", "south"):
            d = rs["L0", h].data
            path = out / f"initial_{h}.nc"
            zero = np.where(d["active"], 0.0, np.nan)
            initial = xr.Dataset(
                {
                    "temperature_anomaly": (
                        ("latitude", "longitude"),
                        zero,
                        {"units": "K"},
                    )
                },
                coords={k: d[k] for k in ("latitude", "longitude")},
                attrs=dict(time="2008-02-01", hemisphere=h, member=member),
            )
            if not started and not path.exists():
                initial.to_netcdf(path)
            with xr.open_dataset(path) as saved:
                xr.testing.assert_identical(initial, saved)
        hook("restart", 0)
        prefix = history.verified_prefix()
        for position, key in enumerate(ORDER[prefix:], prefix):
            phase, h, label = key.split("/")
            i = 1 + position // 4
            r = rs[phase, h]
            folder = out / key

            def state(which, index):
                return endpoint(
                    out / which / h / str(MONTHS[index]) / "states.nc"
                    if index
                    else out / f"initial_{h}.nc"
                )

            previous = state(phase, i - 1)
            cb, ca = (
                (None, None)
                if r.control
                else (state("L_control", i - 1), state("L_control", i))
            )

            def compute(path):
                hook("before", position)
                result = r.month(i, previous, cb, ca, path, completed_states=True)
                np.testing.assert_array_equal(endpoint(path / "states.nc"), result)
                hook("created", position)

            def validate(path):
                hook("validation", position)
                return verify(path, r, i, previous, cb, ca, history.identity)

            audit, mode = recover_or_compute(
                root, folder, REQUIRED, out / "interrupted", compute, validate
            )
            proof = folder / "independent_physical_audit.json"
            if not proof.exists():
                atomic_json(proof, audit)
            assert read(proof) == audit
            hook("validated", position)
            _, deps, _ = history.contract(key, audit)
            history.accept(
                position,
                file_records(root, folder),
                {name: checksum(root / name) for name in deps},
                {},
                audit,
            )
            hook(mode, position)
        assert history.verified_prefix() == len(ORDER)
        return history


if __name__ == "__main__":
    run(Path(sys.argv[1]))
