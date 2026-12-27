"""A01b prospective tests; all mutation is confined to pytest temporary paths."""

import json

import numpy as np
import pytest
import xarray as xr
from scipy.sparse import eye

from ssta_model.analysis import damping_response
from ssta_model.analysis import long_reference as long
from ssta_model.analysis import reference_cache as cache
from ssta_model.analysis import reference_cases as cases
from ssta_model.data.prepare import checksum


def put(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj))


def seal(root, monkeypatch):
    folder = root / cases.BROOT
    manifest = folder / "integrity.json"
    put(
        manifest,
        {
            str(p.relative_to(root)): checksum(p)
            for p in folder.rglob("*")
            if p.is_file()
            and p.name not in ("integrity.json", "postseal_publication_evidence.json")
        },
    )
    monkeypatch.setattr(cases, "B_SEAL", checksum(manifest))
    put(
        folder / "postseal_publication_evidence.json",
        {"integrity_manifest_sha256": checksum(manifest)},
    )


@pytest.fixture
def fixture(tmp_path, monkeypatch):
    # Short synthetic calendar; the real 60-step regression is separate.
    monkeypatch.setattr(cases, "DATES", cases.DATES[:3])
    base = tmp_path / cases.BROOT
    put(
        base / "definition.json",
        {
            "configuration": {
                "simulation": dict(
                    first_month="2008-02",
                    last_month="2013-01",
                    intervals=60,
                    initialization="exact_zero",
                    initial_time="2008-02-01",
                )
            }
        },
    )
    geom = dict(
        lat=np.array([45.0, -45.0]), lon=np.array([10.0, 10.0]), active=np.ones(2, bool)
    )
    cells = np.array([7, 13])
    geometry = (geom, cells, np.ones(2), {}, eye(2, format="csr"), None)
    index = {}
    for case, num in [("B0", 11.0), ("B_control", 22.0)]:
        phase = cases.PHASE[case]
        ds = xr.Dataset(
            {"temperature_anomaly": (("time", "cell"), np.full((2, 2), num))},
            coords=dict(cell=cells, time=cases.DATES[1:]),
            attrs=dict(units="K", experiment="V04-B", phase=phase),
        )
        (base / "response").mkdir(exist_ok=True)
        ds.to_netcdf(base / "response" / (case + "_common_grid.nc"))
        for h, lat in [("north", 45.0), ("south", -45.0)]:
            rows = []
            coords = dict(latitude=[lat], longitude=[10.0])
            for i, date in enumerate(cases.DATES):
                if not i:
                    p = base / f"initial_{h}.nc"
                    d = xr.Dataset(
                        {"temperature_anomaly": (("latitude", "longitude"), [[0.0]])},
                        coords=coords,
                        attrs=dict(time=str(date), units="K"),
                    )
                else:
                    month = str(cases.DATES[i - 1])[:7]
                    p = base / phase / h / month / "states.nc"
                    d = xr.Dataset(
                        {
                            "temperature_anomaly": (
                                ("time", "latitude", "longitude"),
                                [[[num]]],
                            )
                        },
                        coords={**coords, "time": [date]},
                        attrs=dict(
                            month=month,
                            accepted=1,
                            units="K",
                            phase=phase,
                            hemisphere=h,
                        ),
                    )
                p.parent.mkdir(parents=True, exist_ok=True)
                d.to_netcdf(p)
                rows.append(dict(path=str(p.relative_to(tmp_path)), time=str(date)))
            index[phase + "_" + h] = rows
    put(base / "monthly_state_index.json", index)
    seal(tmp_path, monkeypatch)
    return tmp_path, geometry


@pytest.mark.parametrize("missing", [(), ("B0",), ("B_control",), ("B0", "B_control")])
def test_routes(fixture, missing):
    root, geometry = fixture
    for case in missing:
        (root / cases.BROOT / "response" / (case + "_common_grid.nc")).unlink()
    for case, expected in [("B0", 11.0), ("B_control", 22.0)]:
        values, identity, _ = cases.resolve(root, case, geometry)
        np.testing.assert_array_equal(values, expected)
        assert identity["route"] == ("native" if case in missing else "compact")
        assert identity["phase"] == ("B0" if expected == 11 else "control")


@pytest.mark.parametrize("case", ["B0", "B_control"])
def test_missing_or_changed_native(fixture, case):
    root, geometry = fixture
    (root / cases.BROOT / "response" / (case + "_common_grid.nc")).unlink()
    p = root / cases.BROOT / cases.PHASE[case] / "north/2008-02/states.nc"
    p.write_bytes(b"bad")
    with pytest.raises(ValueError, match="checksum"):
        cases.resolve(root, case, geometry)
    p.unlink()
    with pytest.raises(ValueError, match="Missing"):
        cases.resolve(root, case, geometry)


@pytest.mark.parametrize(
    "fault",
    [
        "phase",
        "experiment",
        "units",
        "time",
        "cell",
        "duplicate",
        "nan",
        "dims",
        "variable",
        "mean",
        "forcing",
        "legacy",
        "unbound",
    ],
)
def test_compact_semantics(fixture, monkeypatch, fault):
    root, geometry = fixture
    p = root / cases.BROOT / "response/B0_common_grid.nc"
    d = xr.load_dataset(p)
    if fault == "phase":
        d.attrs["phase"] = "control"
    elif fault == "experiment":
        d.attrs["experiment"] = "V04-J2"
    elif fault == "units":
        d.temperature_anomaly.attrs["units"] = "degC"
    elif fault == "mean":
        d.temperature_anomaly.attrs["cell_methods"] = "time: mean"
    elif fault == "time":
        d["time"] = cases.DATES[:-1]
    elif fault == "forcing":
        d["forcing_month"] = ("time", cases.DATES[1:])
    elif fault == "cell":
        d["cell"] = [13, 7]
    elif fault == "duplicate":
        d["cell"] = [7, 7]
    elif fault == "nan":
        d.temperature_anomaly.values[0, 0] = np.nan
    elif fault == "dims":
        d = d.transpose()
    elif fault == "variable":
        d = d.rename(temperature_anomaly="mean")
    else:
        d.attrs = {"units": "K"}
    d.to_netcdf(p)
    if fault != "unbound":
        seal(root, monkeypatch)
    if fault == "legacy":
        np.testing.assert_array_equal(cases.resolve(root, "B0", geometry)[0], 11.0)
    else:
        with pytest.raises(ValueError):
            cases.resolve(root, "B0", geometry)


@pytest.mark.parametrize(
    "fault",
    [
        "hemisphere",
        "latitude",
        "longitude",
        "month",
        "time",
        "initial",
        "phase",
        "index",
    ],
)
def test_native_semantics(fixture, monkeypatch, fault):
    root, geometry = fixture
    base = root / cases.BROOT
    (base / "response/B0_common_grid.nc").unlink()
    p = base / (
        "initial_north.nc" if fault == "initial" else "B0/north/2008-02/states.nc"
    )
    d = xr.load_dataset(p)
    if fault == "initial":
        d.temperature_anomaly.values[:] = 1.0
    elif fault == "index":
        idx = base / "monthly_state_index.json"
        data = json.loads(idx.read_text())
        data["B0_north"] = data["control_north"]
        put(idx, data)
    elif fault in ("latitude", "longitude"):
        d[fault] = -d[fault].values
    elif fault == "time":
        d["time"] = cases.DATES[:1]
    else:
        d.attrs[fault] = {
            "phase": "control",
            "hemisphere": "south",
            "month": "2008-03",
        }[fault]
    d.to_netcdf(p)
    seal(root, monkeypatch)
    with pytest.raises(ValueError):
        cases.resolve(root, "B0", geometry)


@pytest.mark.parametrize("entry", [long.compare_observations, damping_response.analyze])
def test_reject_before_cache(fixture, monkeypatch, entry):
    root, g = fixture
    monkeypatch.setattr(cases, "context", lambda *a: (g, {}))
    monkeypatch.setattr(long, "_production", lambda *a: {})
    monkeypatch.setattr(cache, "stage_cache", lambda *a: pytest.fail("consulted cache"))
    (root / cases.BROOT / "response/B0_common_grid.nc").write_bytes(b"wrong")
    with pytest.raises(ValueError, match="checksum"):
        entry(root)


NAME = "windows/short/B0.json"


def build(work, key):
    p = work / NAME
    p.parent.mkdir(parents=True)
    cache.derived_json(
        p,
        key + "/" + NAME,
        lambda: {"regions": {"Global": {"area_mean_local_variance_K2": 11}}},
    )


def identity(files=None):
    return cache.identity(
        "V04-L",
        "observations",
        files or {},
        {"months": ["2008-02"]},
        {"B0": {"phase": "B0", "route": "compact"}},
    )


@pytest.mark.parametrize(
    "change",
    [
        "B0",
        "control",
        "native",
        "geometry",
        "mask",
        "weights",
        "observation",
        "basis",
        "pairs",
        "config",
        "parent",
    ],
)
def test_invalidated_files(tmp_path, change):
    p = tmp_path / change
    p.write_bytes(b"first")
    folder = tmp_path / "v2"
    cache.stage_cache(folder, identity({change: checksum(p)}), {NAME}, build)
    p.write_bytes(b"second")
    with pytest.raises(ValueError, match="definition"):
        cache.stage_cache(folder, identity({change: checksum(p)}), {NAME}, build)


@pytest.mark.parametrize(
    "source",
    [
        "long_reference.py",
        "variability.py",
        "reference_cases.py",
        "expanded_annual_response.py",
    ],
)
def test_source_change(tmp_path, monkeypatch, source):
    folder = tmp_path / "v2"
    cache.stage_cache(folder, identity(), {NAME}, build)
    monkeypatch.setattr(
        cache, "checksum", lambda p: "dirty" if p.name == source else checksum(p)
    )
    with pytest.raises(ValueError, match="implementation"):
        cache.stage_cache(folder, identity(), {NAME})


@pytest.mark.parametrize(
    "fault",
    [
        "complete",
        "schema",
        "tamper",
        "corrupt",
        "result",
        "missing",
        "subset",
        "options",
        "route",
        "runtime",
        "experiment",
        "case",
        "record_complete",
        "legacy",
    ],
)
def test_bad_cache(tmp_path, fault):
    folder = tmp_path / "v2"
    deps = identity()
    record = cache.stage_cache(folder, deps, {NAME}, build)
    p = folder / NAME
    if fault == "complete":
        record["complete"] = False
    if fault == "schema":
        record["schema"] = "v1"
    if fault == "tamper":
        record["signature"] = "bad"
    if fault == "corrupt":
        p.write_bytes(b"{")
    if fault == "missing":
        p.unlink()
    if fault == "subset":
        record["products"] = {}
    if fault == "legacy":
        record = {"input_signature": "old", "complete": True}
    if fault == "options":
        deps["definition"]["options"]["months"] = []
    if fault == "route":
        deps["definition"]["cases"]["B0"]["route"] = "native"
    if fault == "runtime":
        deps["runtime"]["numpy"] = "different"
    if fault == "experiment":
        deps["experiment"] = "V04-J2"
    if fault == "case":
        deps["definition"]["cases"]["B0"]["phase"] = "control"
    if fault in ("result", "record_complete"):
        item = json.loads(p.read_bytes())
        if fault == "result":
            item["result"]["regions"]["Global"]["area_mean_local_variance_K2"] = 22
        else:
            item["complete"] = False
        put(p, item)
    put(folder / "complete.json", record)
    with pytest.raises(ValueError):
        cache.stage_cache(folder, deps, {NAME}, build)


def test_restart_reuse_and_isolation(tmp_path):
    old = tmp_path / "analysis" / NAME
    put(old, {"result": "legacy"})
    folder = tmp_path / cache.BASE / "v04l/observations"

    def interrupt(work, key):
        build(work, key)
        raise InterruptedError

    with pytest.raises(InterruptedError):
        cache.stage_cache(folder, identity(), {NAME}, interrupt)
    assert not folder.exists()
    record = cache.stage_cache(folder, identity(), {NAME}, build)
    assert (
        cache.stage_cache(folder, identity(), {NAME}, lambda *a: pytest.fail("rebuilt"))
        == record
    )
    assert json.loads(old.read_bytes()) == {"result": "legacy"}


def test_aggregate_requires_both_phases(tmp_path):
    expected = long.inventory("aggregate")
    assert len(expected) == 6

    def partial(work, key):
        for name in expected:
            if name.startswith("L0_"):
                (work / name).write_bytes(b"test")

    with pytest.raises(ValueError, match="membership"):
        cache.stage_cache(tmp_path / "v2", identity(), expected, partial)
    assert [
        len(long.inventory(k)) for k in ("observations", "spectra", "long", "primary")
    ] == [42, 114, 14, 11]


def test_real_window_transaction_and_dependency_resolution(fixture, monkeypatch):
    """Run the actual selection, window loop, gap computation and cache transaction."""
    root, geometry = fixture
    geometry[3]["Global"] = np.ones(2, bool)
    months = long.observed_windows()["O02_Feb2008_60"]
    dates = (months[0] + np.arange(61)).astype("datetime64[ns]")
    monkeypatch.setattr(cases, "DATES", dates)
    parent = root / "published"
    parent.mkdir()
    for phase in long.PHASES:
        xr.Dataset(
            {
                "temperature_anomaly": (
                    ("endpoint_time", "cell"),
                    np.arange(960.0).reshape(480, 2),
                    {"units": "K"},
                )
            },
            coords={
                "endpoint_time": (long.MONTHS + 1).astype("datetime64[ns]"),
                "cell": geometry[1],
                "forcing_month": long.MONTHS[1:].astype("datetime64[ns]"),
            },
        ).to_netcdf(parent / (phase + "_common.nc"))
    for name, val in [("B0", 11.0), ("B_control", 22.0)]:
        xr.Dataset(
            {"temperature_anomaly": (("time", "cell"), np.full((60, 2), val))},
            coords={"time": dates[1:], "cell": geometry[1]},
            attrs={"units": "K", "phase": cases.PHASE[name]},
        ).to_netcdf(root / cases.BROOT / "response" / (name + "_common_grid.nc"))
    seal(root, monkeypatch)
    monkeypatch.setattr(cases, "context", lambda *a: (geometry, {}))
    monkeypatch.setattr(long, "_production", lambda *a: {})
    monkeypatch.setattr(long, "sealed_parent", lambda *a: parent)
    monkeypatch.setattr(long, "observed_windows", lambda: {"O02_Feb2008_60": months})
    monkeypatch.setattr(long, "groups_with_fronts", lambda r, g: g)
    monkeypatch.setattr(
        long, "observation_context", lambda *a: np.arange(120.0).reshape(60, 2)
    )

    def record(r, v, *args):
        return {
            "regions": {"Global": {"area_mean_local_variance_K2": float(v.var())}},
            "first": float(v[0, 0]),
        }

    monkeypatch.setattr(long, "statistical_record", record)
    good = long.compare_observations(root, use_sealed=True)
    assert len(good["products"]) == 7
    folder = root / long.V2 / "observations/windows/O02_Feb2008_60"
    assert [
        json.loads((folder / (k + ".json")).read_bytes())["result"]["first"]
        for k in cases.PHASE
    ] == [11.0, 22.0]
    assert long.compare_observations(root, use_sealed=True) == good
    p = root / cases.BROOT / "response/B_control_common_grid.nc"
    data = xr.load_dataset(p)
    data.temperature_anomaly.values[:] = 33.0
    data.to_netcdf(p)
    with pytest.raises(ValueError, match="checksum"):
        long.compare_observations(root, use_sealed=True)
    seal(root, monkeypatch)
    with pytest.raises(ValueError, match="definition"):
        long.compare_observations(root, use_sealed=True)


@pytest.mark.parametrize(
    "name",
    [
        "L0_aggregate_complete.json",
        "L_control_aggregate_complete.json",
        "aggregate_complete.json",
    ],
)
@pytest.mark.parametrize("fault", ["complete", "subset", "missing"])
def test_sealed_parent_rejects_bad_markers(tmp_path, name, fault):
    base = tmp_path / long.OUT / "analysis"
    base.mkdir(parents=True)
    records = {}
    for product in long.AGGREGATE:
        p = base / product
        p.write_bytes(b"synthetic")
        records[str(p.relative_to(tmp_path))] = checksum(p)
    for prefix in ("L0_", "L_control_", ""):
        marker = base / (prefix + "aggregate_complete.json")
        products = {
            str((base / n).relative_to(tmp_path)): checksum(base / n)
            for n in long.AGGREGATE
            if n.startswith(prefix)
        }
        if marker.name == name and fault == "subset":
            products.pop(next(iter(products)))
        put(
            marker,
            dict(
                complete=not (marker.name == name and fault == "complete"),
                products=products,
            ),
        )
        records[str(marker.relative_to(tmp_path))] = checksum(marker)
    if fault == "missing":
        (base / "L0_common.nc").unlink()
    with pytest.raises(ValueError):
        long.sealed_parent(tmp_path, records, {})


def test_wrong_result_structure(tmp_path):
    def invalid(work, key):
        p = work / NAME
        p.parent.mkdir(parents=True)
        cache.derived_json(p, key + "/" + NAME, lambda: {"unexpected": 11})

    with pytest.raises(ValueError, match="result"):
        cache.stage_cache(tmp_path / "v2", identity(), {NAME}, invalid)


def test_material_context_inputs(tmp_path, monkeypatch):
    """Exercise the real dependency enumeration, not just the key serializer."""
    from pathlib import Path

    root = tmp_path
    grid = Path(cases.O02) / "common_grid_model.nc"
    weight = Path(cases.O01) / "model_volume_weights.npz"
    basis = Path(cases.O02) / "eof_primary_Global_observed_basis.nc"
    pair = Path(cases.O02) / "pairs_North_Atlantic.npz"
    mask = cases.SUPPORT / "common_support_classification.nc"
    files = [grid, weight, Path(cases.OBSERVATIONS), mask]
    for h in ("north", "south"):
        files.extend(
            [
                Path(f"reference/{h}_geometry_initial.nc"),
                Path(f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"),
            ]
        )
    for name in cases.REGION_NAMES:
        slug = name.replace(" ", "_")
        files.append(Path(cases.O02) / f"eof_primary_{slug}_observed_basis.nc")
        if name in cases.REGION_NAMES[3:]:
            files.append(Path(cases.O02) / f"pairs_{slug}.npz")
    for p in files:
        (root / p).parent.mkdir(parents=True, exist_ok=True)
        (root / p).write_bytes(b"fixture")
    xr.Dataset(
        dict(latitude=("cell", [45.0]), longitude=("cell", [10.0]), H_m=("cell", [1.0]))
    ).to_netcdf(root / grid)
    frozen = root / cases.FROZEN
    put(frozen, {"ssta-model/" + str(p): checksum(root / p) for p in files})
    monkeypatch.setattr(cases, "FROZEN_SHA", checksum(frozen))
    seal_path = root / cases.SUPPORT / "integrity.json"
    put(seal_path, {str(mask): checksum(root / mask)})
    monkeypatch.setattr(cases, "SUPPORT_SHA", checksum(seal_path))
    config = root / cases.CONFIG
    config.parent.mkdir(parents=True)
    config.write_text('[inputs]\nreference="reference"\n')
    monkeypatch.setattr(
        cases,
        "common_geometry",
        lambda r: (
            {"active": np.ones(1, bool)},
            np.array([0]),
            np.ones(1),
            {},
            eye(1, format="csr"),
            None,
        ),
    )
    _, proof = cases.context(root, "observations")
    assert set(map(str, files)) <= proof.keys()
    for path in (
        grid,
        weight,
        basis,
        pair,
        mask,
        Path(cases.OBSERVATIONS),
        Path("reference/north_geometry_initial.nc"),
    ):
        original = (root / path).read_bytes()
        (root / path).write_bytes(b"altered")
        with pytest.raises(ValueError, match="checksum"):
            cases.context(root, "observations")
        (root / path).write_bytes(original)
    config.write_text(config.read_text() + "option=1\n")
    assert cases.context(root, "observations")[1] != proof
