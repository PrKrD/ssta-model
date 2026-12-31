"""E05 archive transactions and audit counterexamples."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model.archive import Collection, pack
from ssta_model.data import preview_cache as cache
from ssta_model.data.prepare import checksum
from ssta_model.interactive_preview import parameters, verify_result
from tests import test_e04g6c

portable = test_e04g6c.portable


def test_bounds():
    x = np.array([np.nan, 0.0, -0.00005, 0.00005, -3.79, 4.0])
    assert pack(x, "reference").tobytes() == x.tobytes()
    assert pack(x, "routine").tolist() == [-(2**31), 0, 0, 0, -37900, 40000]
    assert (pack(np.full(4, np.nan), "visual") == -32768).all()
    with pytest.raises(OverflowError):
        pack(np.array([-327.68]), "visual")
    with pytest.raises(OverflowError):
        pack(np.array([1e308]), "routine")
    with pytest.raises(ValueError):
        pack(x.astype("f4"), "reference")
    with pytest.raises(ValueError):
        pack(np.array([np.inf]), "routine")


@pytest.mark.parametrize(
    "profile,cadence,n",
    [("reference", "monthly", 1), ("routine", "daily", 29), ("visual", "half-day", 58)],
)
def test_collection(portable, tmp_path, profile, cadence, n):
    run = portable("r", backend="C")
    path = tmp_path / "out"
    a = Collection.create(path, run, profile=profile, cadence=cadence)
    first = a.append(run)
    with a.open("north") as ds:
        assert ds.sizes["time"] == n and ds.time.values[-1] == np.datetime64(
            "2008-03-01"
        )
        for phase in ("control", "B0"):
            x = run.snapshot(phase)
            np.testing.assert_allclose(
                ds[phase][-1], x, rtol=0, atol=ds[phase].rounding_bound_K + 1e-14
            )
        assert ds.B0.isel(time=0, latitude=slice(0, 1)).shape[0] == 1
    assert "budget" in a.summary()["2008-02"]["B0/north"]
    b = Collection(path, first)
    last = b.append(run)
    with pytest.raises(ValueError):
        Collection(path, first)
    (path / ".writing-orphan").mkdir()
    assert Collection(path, last).end == 2
    (b.blocks[0] / "summary.json").write_text("{}")
    with pytest.raises(ValueError):
        Collection(path, last)


def test_interactive(portable, tmp_path):
    r = portable("r", service="interactive")
    with pytest.raises(ValueError):
        Collection.create(tmp_path / "bad", r)
    a = Collection.create(tmp_path / "ok", r, profile="visual")
    a.append(r)
    with a.open("south") as ds:
        assert set(ds.data_vars) == {"B0"}


def test_relocation_and_invalid_states(portable, tmp_path):
    r = portable("r", backend="C")
    r.month()
    p, pin = r.checkpoint("exact")
    with pytest.raises(FileExistsError):
        r.checkpoint("exact")
    copy = tmp_path / "copy"
    shutil.copyfile(p, copy)
    with pytest.raises((ValueError, RuntimeError)):
        portable("missing", restart=(copy, pin), backend="C")
    with np.load(copy) as f:
        data = dict(f)
    for i, k in enumerate(["precision", "absent", "policy"]):
        bad = data.copy()
        if k == "precision":
            bad["B0/north"] = data["B0/north"].astype("f4")
        elif k == "absent":
            bad.pop("control/south")
        else:
            v = json.loads(str(data["identity"]))
            v["policy"]["hours"] = 24
            bad["identity"] = json.dumps(v)
        with copy.open("wb") as f:
            np.savez(f, **bad)
        with pytest.raises(ValueError):
            portable(
                str(i),
                backend="C",
                restart=(copy, checksum(copy)),
                restart_cache=p.parent / "native",
            )


def test_preparation_dependencies(tmp_path, monkeypatch):
    monkeypatch.delenv("SSTA_DATA_ROOT", raising=False)
    root = Path(__file__).resolve().parents[1]
    shutil.copytree(root / "configs", tmp_path / "configs")
    paths = cache.sources(tmp_path)
    for p in paths:
        if not p.exists():
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b"input")

    original_key = cache.cache_identity

    class Captured(Exception):
        pass

    def snapshot():
        def capture(spec):
            raise Captured(original_key(spec))

        monkeypatch.setattr(cache, "cache_identity", capture)
        with pytest.raises(Captured) as e:
            cache.prepare_cache(tmp_path)
        return str(e.value)

    before = snapshot()
    for key in (
        "data/model_inputs.py",
        "core/configuration.py",
        "data/runtime.py",
        "physics/advection.py",
        "surface_damping.toml",
        "historical_surface_flux_bilinear_h.toml",
        "north_era5_ssta.nc",
    ):
        path = next(p for p in paths if str(p).endswith(key))
        original = path.read_bytes()
        path.write_bytes(original + b"\n")
        assert before != snapshot()
        path.write_bytes(original)
    p = tmp_path / "configs/historical_surface_flux_bilinear_h.toml"
    p.write_text(p.read_text().replace('kind = "era5"', 'kind = "scalar"'))
    with pytest.raises(ValueError, match="January"):
        cache.prepare_cache(tmp_path)


def test_preview_inventory(tmp_path):
    root = tmp_path
    settings = parameters()
    dates = np.arange("1979-01", "1981-01", dtype="datetime64[M]")
    months = dates.astype(str).tolist()
    (root / "model").mkdir()
    x = np.ones((24, 1, 1))
    ds = xr.Dataset(
        {
            k: (("time", "latitude", "longitude"), x)
            for k in ("sst_anomaly", "control", "control_boundary")
        },
        coords={
            "month": ("time", months),
            "time": (dates + 1).astype("datetime64[ns]"),
        },
        attrs={"parameters_json": json.dumps(settings), "identity": "expected"},
    )
    ds.control_boundary.attrs["origin"] = "computed-f64-v2"
    for k in ("H", "area", "active", "core"):
        ds[k] = (("latitude", "longitude"), x[0])
    for h in ("north", "south"):
        ds.to_netcdf(root / "model" / f"{h}.nc")
    for prefix, role in [
        ("display", "preview_model"),
        ("display/control", "matched_no_advection_control"),
    ]:
        folder = root / prefix
        (folder / "frames").mkdir(parents=True)
        frames = []
        for i in range(24):
            name = f"frames/{i:04d}.bin"
            p = folder / name
            p.write_bytes(bytes(8))
            frames.append(dict(file=name, sha256=checksum(p)))
        for name in ("depth", "coverage"):
            (folder / (name + ".bin")).write_bytes(bytes(4))
        (folder / "manifest.json").write_text(
            json.dumps(
                dict(
                    role=role,
                    timestamps=[f"{month}-01T00:00:00Z" for month in dates + 1],
                    configuration_identity="expected",
                    parameters=settings,
                    months=months,
                    grid=dict(cells=[{}]),
                    frames=frames,
                    format="sst-comparison-f32-v4",
                )
            )
        )
    summary = root / "summary.json"
    summary.write_text(
        json.dumps(
            dict(
                parameters=settings,
                identity="expected",
                diagnostics={
                    h: {"control": [{}] * 23, "model": [{}] * 23}
                    for h in ("north", "south")
                },
            )
        )
    )
    files = {
        str(p.relative_to(root)): checksum(p)
        for p in root.rglob("*")
        if p.is_file() and p != summary
    }
    record = dict(
        files=files,
        months=months,
        identity="expected",
        summary_sha256=checksum(summary),
    )

    def check():
        (root / "integrity.json").write_text(json.dumps(record))
        return verify_result(root, "expected")

    assert check()
    pin = record.pop("summary_sha256")
    assert not check()
    record["summary_sha256"] = pin
    for k in ("model/north.nc", "display/frames/0001.bin", "display/control/depth.bin"):
        v = files.pop(k)
        assert not check()
        files[k] = v
    extra = root / "display/extra"
    extra.touch()
    assert not check()
    extra.unlink()
    record["months"] = months[:-1]
    assert not check()
    record["months"] = months
    frame = root / "display/frames/0001.bin"
    frame.write_bytes(b"abcdefgh")
    files["display/frames/0001.bin"] = checksum(frame)
    assert not check()
    frame.write_bytes(bytes(8))
    files["display/frames/0001.bin"] = checksum(frame)
    model = root / "model/north.nc"
    ds.assign_coords(time=ds.time + np.timedelta64(1, "D")).to_netcdf(model)
    files["model/north.nc"] = checksum(model)
    assert not check()
    ds.to_netcdf(model)
    files["model/north.nc"] = checksum(model)
    assert check()
    summary.write_text("{}")
    assert not check()
