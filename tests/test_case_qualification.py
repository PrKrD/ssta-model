"""E02a-2: no model steps, production writes, display inputs or archive access."""

import hashlib
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model import b_case as b
from ssta_model import prescribed_subsurface_experiment as donor
from ssta_model import unreconstructed_atmospheric_forcing as direct
from ssta_model.analysis.forcing_characterization import block_operator
from ssta_model.analysis.long_reference import (
    observation_clock,
    observed_windows,
    spectral_clock,
    spectral_summary,
)
from ssta_model.data import annual24
from ssta_model.data.annual24 import CALENDAR, checked_fields, load_pair
from ssta_model.data.original_sources import verified_data_path
from ssta_model.expanded_annual_forcing import AnnualForcing, validate_tiles
from ssta_model.fixed_layer_baseline import MonthlyRunner
from ssta_model.physics.masked_advection import LEGACY, OPERATOR
from ssta_model.physics.paired_exchange import paired_exchange
from tests.test_paired_exchange import example


@pytest.fixture
def pair(tmp_path):
    p = tmp_path / b.CONFIG
    p.parent.mkdir()
    p.write_bytes(Path(b.CONFIG).read_bytes())
    d, g, grid = example()
    d.update(
        core=np.zeros(grid.shape, bool),
        east=np.full(grid.shape, 100.0),
        south=np.zeros(grid.shape),
    )
    d["core"].ravel()[grid.active] = True
    d["east"][2, 5] *= 2
    item = dict(
        data=d,
        geometry=g,
        grid=grid,
        exchange=paired_exchange(grid, d["area"], d["H"]),
        circulation_selection=dict(
            source="cnes_cls22_supplied", support="e3_complete_known_faces"
        ),
    )
    maps = np.ones((24, *grid.shape))
    forcing = AnnualForcing(np.ones((61, 24)), maps, -maps, {"fixture": "synthetic"})
    seal = hashlib.sha256(
        json.dumps(b.input_manifest(item, forcing, "north"), sort_keys=True).encode()
    ).hexdigest()
    return item, forcing, seal


def test_headless_pair(tmp_path, pair):
    item, f, seal = pair
    record = b.qualify_pair(tmp_path, item, f, "north", seal)
    m = record["cases"]["B0"]
    assert m["operator"] == OPERATOR and m["advection"]["backend"] == "numpy"
    assert m["gamma"] == 16.072239642825945 and m["kappa"] == 1000
    assert m["days"] == 0.5 and m["cg_rtol"] == 1e-14 and m["cfl"] == 0.25
    assert record["cases"]["control"]["advection"] is None
    assert record["cases"]["control"]["geometry"] == m["geometry"]
    assert not (tmp_path / "runs").exists()
    item["data"]["H"][0, 0] += 1
    with pytest.raises(ValueError, match="manifest"):
        b.qualify_pair(tmp_path, item, f, "north", seal)


@pytest.mark.parametrize(
    "old,new",
    [
        ("16.072239642825945", "16"),
        ("1000.0", "999.0"),
        ("2008-02", "2008-03"),
        ("intervals = 60", "intervals = 59"),
        ("crank_nicolson", "backward_euler"),
        ("0.25", "0.2"),
        ("1e-14", "1e-9"),
        ("ABA", "BAB"),
    ],
)
def test_config_drift(tmp_path, pair, old, new):
    p = tmp_path / b.CONFIG
    p.write_text(p.read_text().replace(old, new, 1))
    with pytest.raises(ValueError, match="Frozen"):
        donor.config(tmp_path)
    assert not (tmp_path / "runs").exists()


@pytest.mark.parametrize(
    "key,bad",
    [
        ("operator", LEGACY),
        ("backend", "native"),
        ("circulation", "other"),
        ("phase", "control"),
        ("days", 1.0),
        ("gamma", 16.0),
        ("kappa", 900.0),
        ("method", "other"),
    ],
)
def test_executed_case(tmp_path, pair, key, bad):
    item, f, _ = pair
    c = b.resolve(tmp_path, "B0", "north", 0.5, "numpy")
    r = MonthlyRunner(
        tmp_path,
        {},
        item,
        "north",
        days=0.5,
        configuration_path=b.CONFIG,
        forcing_provider=f,
        months=b.MONTHS,
        b_case=c,
        preflight_only=True,
    )
    r.case = replace(c, **{key: bad})
    with pytest.raises(ValueError, match="Executed"):
        r.effective_case()
    with pytest.raises(RuntimeError, match="cannot integrate"):
        r.month(1, None, None, None, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_relocation(tmp_path, monkeypatch):
    root = tmp_path.resolve() / "repo"
    root.mkdir()
    alt = tmp_path.resolve() / "alt"
    alt.mkdir()
    monkeypatch.setenv("SSTA_DATA_ROOT", str(alt))

    def read(name="data/x", size=0):
        return verified_data_path(
            root, name, 2, hashlib.sha256(b"ok").hexdigest(), output_bytes=size
        )

    with pytest.raises(FileNotFoundError):
        read()
    (alt / "x").write_bytes(b"ok")
    assert read() == alt / "x"
    with pytest.raises(OSError, match="capacity"):
        read(size=10**30)
    for name in ["data/../x", "data/temp/x", "/x"]:
        with pytest.raises(ValueError):
            read(name)
    (alt / "x").write_bytes(b"no")
    with pytest.raises(ValueError, match="fingerprint"):
        read()
    (alt / "link").symlink_to(alt / "x")
    with pytest.raises(ValueError, match="Symlink"):
        read("data/link")
    (root / "data").mkdir()
    (root / "data/x").write_bytes(b"ok")
    with pytest.raises(ValueError, match="Ambiguous"):
        read()


def clock(months):
    a = months.astype("datetime64[ns]")
    z = (months + 1).astype("datetime64[ns]")
    return a + (z - a) // 2, np.column_stack([a, z])


@pytest.mark.parametrize("module,h,offset", [(donor, "north", 0), (direct, "south", 2)])
def test_donor(tmp_path, monkeypatch, module, h, offset):
    path = tmp_path / donor.DESTINATION / "model_grid_subsurface_source.nc"
    path.parent.mkdir(parents=True)
    mid, bounds = clock(b.MONTHS[1:])
    x = np.arange(240.0).reshape(60, 4)
    ds = xr.Dataset(
        {
            "incoming_anomaly_transport": (
                ("time", "computational_cell"),
                x,
                {"units": "K m3 s-1"},
            )
        },
        coords=dict(time=mid, computational_cell=np.arange(4)),
        attrs={
            "geometry_reference": "V02-R North then South, original area/volume/active masks"
        },
    )
    ds.to_netcdf(path)
    monkeypatch.setattr(donor, "DONOR_SHA256", donor.checksum(path))
    item = dict(data=dict(active=np.ones((1, 2), bool), area=np.ones((1, 2))))
    f = module.SubsurfaceSource(tmp_path, h, item, True)
    assert (bounds[0, 1] - bounds[0, 0]) / np.timedelta64(1, "D") == 29
    for i in [1, 60]:
        np.testing.assert_array_equal(
            f(i)[donor.SOURCE_NAME][0], x[i - 1, offset : offset + 2] * 1025 * 3990
        )
    for i in [0, -1, 61, True, 1.5]:
        with pytest.raises(ValueError, match="interval"):
            f(i)
    for t in (mid + np.timedelta64(1, "D"), mid[::-1], np.repeat(mid[:1], 60)):
        with pytest.raises(ValueError, match="calendar"):
            donor.donor_values(ds.assign_coords(time=t), h, (1, 2))
    with pytest.raises(ValueError, match="layout"):
        donor.donor_values(ds.isel(computational_cell=slice(None, None, -1)), h, (1, 2))
    ds.assign(
        incoming_anomaly_transport=ds.incoming_anomaly_transport.roll(
            computational_cell=2
        )
    ).to_netcdf(path)
    with pytest.raises(ValueError, match="fingerprint"):
        module.SubsurfaceSource(tmp_path, h, item, True)


def test_annual_labels_and_signs(tmp_path, monkeypatch):
    mode = np.arange(1, 25)
    lat, lon = [40.0, 39.0], [0.0, 180.0]
    pcs = np.arange(574 * 24, dtype=float).reshape(574, 24)
    scores = xr.Dataset(
        dict(standardized_pc=(("time", "mode"), pcs, dict(units="1", ddof=1))),
        coords=dict(time=CALENDAR.astype("datetime64[ns]"), mode=mode),
        attrs=dict(
            hemisphere="north",
            intercept="not applicable; monthly climatology removed; no detrending",
        ),
    )
    v = (
        ("mode", "latitude", "longitude"),
        np.arange(96.0).reshape(24, 2, 2),
        dict(units="W m-2 per dimensionless PC"),
    )
    maps = xr.Dataset(
        dict(ekman=v, turbulent=v),
        coords=dict(latitude=lat, longitude=lon, mode=mode),
        attrs=dict(representation="annual24_intercept_free"),
    )

    def get(s=scores, m=maps):
        return checked_fields(s, m, "north", b.MONTHS, lat, lon)

    p, t, e = get()
    before = AnnualForcing(p, t, e, {})(1)[0]
    np.testing.assert_array_equal(before, sum(p[1, k] * t[k] for k in range(24)))
    np.testing.assert_array_equal(before, AnnualForcing(-p, -t, -e, {})(1)[0])
    wrong = maps.copy(deep=True)
    wrong.ekman.attrs["units"] = "K"
    for m in [
        maps.isel(mode=slice(None, None, -1)),
        maps.reindex(latitude=lat[::-1]),
        maps.assign_coords(longitude=[180, 0]),
        wrong,
        maps.transpose("latitude", "mode", "longitude"),
    ]:
        with pytest.raises(ValueError):
            get(m=m)
    for s in [
        scores.assign_attrs(hemisphere="south"),
        scores.isel(time=slice(1, None)),
        scores.assign_coords(time=scores.time.values + np.timedelta64(1, "D")),
        scores.isel(mode=slice(None, None, -1)),
    ]:
        with pytest.raises(ValueError):
            get(s=s)
    basis = tmp_path / "basis.nc"
    runtime = (
        tmp_path
        / "runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/north_runtime.nc"
    )
    runtime.parent.mkdir(parents=True)
    scores.to_netcdf(basis)
    maps.to_netcdf(runtime)
    monkeypatch.setitem(
        annual24.PAIRS,
        "north",
        (donor.checksum(basis), donor.checksum(runtime)),
    )
    for a, z in [(-pcs, t), (pcs, -t), (pcs, t[::-1]), (-pcs, -t)]:
        changed = scores.copy(deep=True)
        changed.standardized_pc.values[:] = a
        changed.to_netcdf(basis)
        response = maps.copy(deep=True)
        response.ekman.values[:] = z
        response.turbulent.values[:] = z
        response.to_netcdf(runtime)
        with pytest.raises(ValueError, match="fingerprint"):
            load_pair(tmp_path, "north", "basis.nc", b.MONTHS)


def test_whole_parents():
    m = np.array([[0, 0, 1, 1, 2, 2, 3, 3]])
    area = np.arange(1.0, 9.0)[None, :]
    field = area**2
    active = np.ones_like(m, bool)
    active[0, 3] = False
    expected = [
        np.average(field[(m == i) & active], weights=area[(m == i) & active])
        for i in range(4)
    ]
    for width in [2, 4, 8, 240]:
        validate_tiles(m, width)
        actual = []
        for i in range(0, 8, width):
            sl = np.s_[:, i : i + width]
            op = block_operator(m[sl], area[sl], active[sl], np.unique(m[sl]))
            actual.extend(op @ field[sl].ravel())
        np.testing.assert_allclose(actual, expected, rtol=1e-12)
    for width in [0, 1, 3, 5]:
        with pytest.raises(ValueError):
            validate_tiles(m, width)
    with pytest.raises(ValueError):
        validate_tiles(np.roll(m, 1, axis=1), 4)


def test_argo_clocks():
    months = np.datetime64("2004-01", "M") + np.arange(180)
    mid, bounds = clock(months)
    ds = xr.Dataset(
        dict(time_bounds=(("time", "bounds"), bounds)),
        coords=dict(time=("time", mid, {"bounds": "time_bounds"})),
    )
    field = np.arange(360.0).reshape(180, 2)
    idx, c = observation_clock(ds, months)
    assert set((bounds[:, 1] - bounds[:, 0]) / np.timedelta64(1, "D")) == {
        28,
        29,
        30,
        31,
    }
    assert c["observation_midpoints"][49] == "2008-02-15T12:00:00"
    assert c["observation_bounds"][49] == ["2008-02-01T00:00:00", "2008-03-01T00:00:00"]
    for labels in observed_windows().values():
        indices, sample = observation_clock(ds, labels)
        record = spectral_clock(labels, sample)
        model = spectral_clock(labels)
        assert (
            len(indices)
            == len(record["model_endpoint_times"])
            == len(sample["observation_bounds"])
        )
        assert model["sample"]["sample_kind"] == "completed model endpoint"
        np.testing.assert_array_equal(
            model["model_endpoint_times"],
            bounds[indices, 1].astype("datetime64[s]").astype(str),
        )
        np.testing.assert_array_equal(
            record["model_interval_starts"],
            bounds[indices, 0].astype("datetime64[s]").astype(str),
        )
        np.testing.assert_array_equal(
            sample["observation_midpoints"],
            mid[indices].astype("datetime64[s]").astype(str),
        )
    np.testing.assert_array_equal(idx, np.arange(180))
    np.testing.assert_equal(
        spectral_summary(field, np.ones(2)), spectral_summary(field[idx], np.ones(2))
    )
    with pytest.raises(ValueError):
        observation_clock(ds, months[::-1])
    with pytest.raises(ValueError):
        observation_clock(ds.assign_coords(time=bounds[:, 1]), months)


@pytest.mark.parametrize(
    "key",
    [
        "area",
        "active",
        "core",
        "east",
        "latitude",
        "south",
        "longitude",
        "pcs",
        "ekman",
        "turbulent",
    ],
)
def test_prepared_identity_drift(tmp_path, pair, key):
    item, f, seal = pair
    v = item["data"][key] if key in item["data"] else getattr(f, key)
    v.flat[0] = not v.flat[0] if v.dtype == bool else v.flat[0] + 1
    with pytest.raises(ValueError, match="manifest"):
        b.qualify_pair(tmp_path, item, f, "north", seal)


def test_qualified_solver_and_exchange(tmp_path, pair, monkeypatch):
    from ssta_model.core import preview

    item, f, seal = pair
    monkeypatch.setattr(preview, "ADVECTION_CFL", 0.5)
    with pytest.raises(ValueError, match="Executed"):
        b.qualify_pair(tmp_path, item, f, "north", seal)
    item["exchange"]["lambda"][2, 5] += 1
    with pytest.raises(ValueError, match="exchange"):
        b.qualify_pair(tmp_path, item, f, "north", seal)
