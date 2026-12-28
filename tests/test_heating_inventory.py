"""Small two-hemisphere on-disk fixture; no real cache or model execution."""

import json

import numpy as np
import pytest
import xarray as xr

from ssta_model.core.coupling import supported_heating
from ssta_model.data import ekman_mean_gradient as q


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    monkeypatch.delenv("SSTA_DATA_ROOT", raising=False)
    root = tmp_path.resolve()
    for name in (
        "physics/ekman_mean_gradient.py",
        "data/ekman_mean_gradient.py",
        "analysis/circulation.py",
        "data/wind_stress.py",
        "data/preview.py",
    ):
        p = root / "src/ssta_model" / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(name)
    processed = root / "data/processed"
    external = root / q.EXTERNAL
    base = root / "base"
    for p in (processed, external, base):
        p.mkdir(parents=True)
    lat = np.r_[43:39:-1, -40:-44:-1]
    lon = np.arange(4) * 90.0
    dims = ("latitude", "longitude")
    coords = dict(latitude=lat, longitude=lon)
    grid = np.ones((8, 4))
    xr.Dataset(
        {k: (dims, grid) for k in ("ocean", "model_active", "model_cell_area")},
        coords=coords,
    ).to_netcdf(processed / "mean_circulation_era5_1979_2025.nc")
    sources, products = {}, {}
    for i, h in enumerate(("north", "south")):
        y = lat[i * 4 : i * 4 + 4]
        xr.Dataset(
            dict(
                sst_climatology=(
                    ("month", *dims),
                    np.broadcast_to(273 + y[:, None], (12, 4, 4)),
                    dict(units="K"),
                )
            ),
            coords=dict(latitude=y, longitude=lon, month=np.arange(1, 13)),
            attrs=dict(
                provenance_json=json.dumps(dict(climatology_years=[1979, 2025]))
            ),
        ).to_netcdf(processed / f"{h}_era5_ssta.nc")
        for c in ("eastward", "northward"):
            path = external / f"{h}_{c}.nc"
            xr.Dataset(
                dict(
                    coefficient=(
                        ("mode", *dims),
                        np.ones((12, 8, 4)),
                        dict(units="N m-2 per EOF-training PC SD"),
                    ),
                    intercept=(dims, grid, dict(units="N m-2")),
                ),
                coords=dict(mode=np.arange(1, 13), **coords),
                attrs=dict(
                    hemisphere=h,
                    target=c + "_stress",
                    method="joint",
                    first_month="1979-01",
                    last_month="2026-10",
                    n_samples=574,
                    pilot=0,
                    native_resolution_primary=1,
                    pc_scaling="original EOF-training sample SD; regression-sample centring only",
                ),
            ).to_netcdf(path)
            sources[path.name] = dict(sha256=q.checksum(path))
        path = base / f"{h}.npz"
        np.savez(
            path,
            active=np.ones((2, 2), bool),
            native_mapping=np.arange(4).reshape(2, 2).repeat(2, 0).repeat(2, 1),
        )
        products[path.name] = q.checksum(path)
    (external / "manifest.json").write_text(json.dumps(dict(sources=sources)))
    (base / "manifest.json").write_text(
        json.dumps(dict(identity="fixture", products=products))
    )
    return root, base, "fixture"


def test_cold_warm(inputs):
    p, m = q.prepare_heating(*inputs)
    cold = [q.load_heating(p, h, m)["coefficient"] for h in ("north", "south")]
    assert (cold[0] > 0).all() and (cold[1] < 0).all()
    assert q.prepare_heating(*inputs) == (p, m)
    for h, v in zip(("north", "south"), cold):
        np.testing.assert_array_equal(q.load_heating(p, h, m)["coefficient"], v)
    (inputs[0] / "src/ssta_model/data/wind_stress.py").write_text("changed")
    assert q.prepare_heating(*inputs)[0] != p and p.exists()


@pytest.mark.parametrize(
    "damage",
    [
        "empty",
        "omit",
        "extra",
        "swap",
        "bytes",
        "link",
        "labels",
        "incomplete",
        "schema",
        "source",
        "missing",
        "size",
        "base",
    ],
)
def test_damage(inputs, damage):
    p, m = q.prepare_heating(*inputs)
    f = p / "north.npz"
    products = m["products"]
    if damage == "empty":
        products.clear()
    if damage == "omit":
        del products[f.name]
    if damage == "extra":
        (p / "other").touch()
    if damage == "missing":
        f.rename(p / "absent")
    if damage == "swap":
        f.write_bytes((p / "south.npz").read_bytes())
    if damage == "bytes":
        f.write_bytes(b"bad")
    if damage == "link":
        f.rename(p.parent / "outside")
        f.symlink_to(p.parent / "outside")
    if damage == "labels":
        with np.load(f) as a:
            fields = dict(a)
        fields["mode"] = fields["mode"][::-1]
        np.savez(f, **fields)
    if damage in ("labels", "swap"):
        products[f.name] = [q.checksum(f), f.stat().st_size]
    if damage == "incomplete":
        m["complete"] = False
    if damage == "schema":
        m["spec"]["schema"] = "v1"
    if damage == "size":
        products[f.name][1] += 1
    if damage == "source":
        (inputs[0] / q.EXTERNAL / "north_eastward.nc").write_bytes(b"bad")
    if damage == "base":
        (inputs[1] / "north.npz").write_bytes(b"bad")
    (p / "manifest.json").write_text(json.dumps(m))
    with pytest.raises(ValueError):
        q.prepare_heating(*inputs)
    assert p.exists()


def test_interrupted(inputs, monkeypatch):
    def interrupt(root, external, stage, *args):
        (stage / "north.npz").touch()
        raise InterruptedError

    monkeypatch.setattr(q, "_build", interrupt)
    with pytest.raises(InterruptedError):
        q.prepare_heating(*inputs)
    assert not list(
        (inputs[0] / "runs/application_cache/ekman_mean_gradient").iterdir()
    )


def test_volume_and_support():
    wet = np.array([[True, True, True, False]])
    required = np.array([[True, True, False, False]])
    area = np.array([[1.0, 2.0, 4.0, 8.0]])
    depth = np.array([[2.0, 3.0, 5.0, 7.0]])
    field = np.array([[[0.0, 7.0, np.nan, np.nan]]])

    def coarse():
        return q.coarse_heating(
            field, area, wet, np.zeros_like(area, int), (1, 1), required=required
        )

    v, f, s = coarse()
    np.testing.assert_array_equal(s, required)
    assert f.item() == 3 / 7
    seconds = 29 * 86400
    heat = v.item() * area[wet].sum() * seconds
    assert heat == 14 * seconds
    assert heat / (1025 * 3990 * (area * depth)[wet].sum()) == 14 * seconds / (
        1025 * 3990 * 28
    )
    field[0, 0, 0] = np.nan
    with pytest.raises(ValueError):
        coarse()
    with pytest.raises(ValueError):
        supported_heating(field[0], wet)
    field[0, 0, 0] = 0
    values, s = supported_heating(field[0], wet, required.astype(float))
    np.testing.assert_array_equal(s, required)
    np.testing.assert_array_equal(values, [[0, 7, 0, 0]])


def test_missing_required_stress(inputs):
    external = inputs[0] / q.EXTERNAL
    p = external / "south_eastward.nc"
    with xr.open_dataset(p) as ds:
        changed = ds.load()
    changed.coefficient.values[0, 5, 0] = np.nan
    changed.to_netcdf(p)
    manifest = external / "manifest.json"
    provenance = json.loads(manifest.read_text())
    provenance["sources"][p.name]["sha256"] = q.checksum(p)
    manifest.write_text(json.dumps(provenance))
    with pytest.raises(ValueError, match="Missing required"):
        q.prepare_heating(*inputs)
    assert not list(
        (inputs[0] / "runs/application_cache/ekman_mean_gradient").iterdir()
    )
