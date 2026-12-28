"""Regional selection and interpretation cannot alter scientific transport kernels."""

from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis.paint_drop_audit import centroid, periodic_grid_distance
from ssta_model.paint_drop import REGIONS, choose_patch, integrate, load_inputs
from ssta_model.physics.masked_advection import WetFaces


@pytest.mark.parametrize("region", list(REGIONS))
def test_deterministic_same_size_regional_patch_and_full_buffer(region):
    c = REGIONS[region]
    y, x = c["target"]
    lat = np.arange(y + 6.125, y - 6, -0.5)
    lon = np.arange(x - 8 + 0.125, x + 8, 0.5) % 360
    core = np.ones((len(lat), len(lon)), bool)
    data = dict(latitude=lat, longitude=lon, core=core, area=np.ones(core.shape))
    patch, record = choose_patch(data, core, region)
    assert patch.sum() == 64 and record["buffer_cells"] == 256
    assert (record["centre_latitude"], record["centre_longitude"]) == (y, x)
    np.testing.assert_array_equal(choose_patch(data, core, region)[0], patch)
    with pytest.raises(ValueError, match="No fully supported"):
        choose_patch(data, np.zeros_like(core), region)


def test_dateline_patch_and_centroid_have_no_false_zero_longitude_jump():
    lat = np.arange(46.125, 34, -0.5)
    lon = np.arange(170.125, 188, 0.5) % 360
    core = np.ones((len(lat), len(lon)), bool)
    data = dict(latitude=lat, longitude=lon, core=core, area=np.ones(core.shape))
    region = dict(target=(40, 179), latitude=(40, 40), longitude=(179, 179))
    patch, _ = choose_patch(data, core, region)
    assert patch.sum() == 64
    result = centroid(patch.astype(float), np.ones(core.shape), lat, lon)
    assert abs(result["longitude"]) > 175
    wrapped = centroid(
        np.ones((1, 2)), np.ones((1, 2)), np.array([40.0]), np.array([-179.0, 179.0])
    )
    assert abs(abs(wrapped["longitude"]) - 180) < 1e-12
    assert (
        centroid(
            np.zeros((1, 2)),
            np.ones((1, 2)),
            np.array([40.0]),
            np.array([-179.0, 179.0]),
        )["latitude"]
        is None
    )


def test_periodic_grid_distance_is_explicit_cardinal_distance():
    targets = np.zeros((3, 8), bool)
    targets[1, 0] = True
    distances = periodic_grid_distance(targets)
    assert distances[1, -1] == 1 and distances[0, -1] == 2
    assert np.isinf(periodic_grid_distance(np.zeros_like(targets))).all()


@pytest.mark.parametrize("hemisphere,value", [("north", 1.0), ("south", 2.0)])
def test_matching_original_pc_hemisphere_and_calendar(monkeypatch, hemisphere, value):
    pcs = np.full((61, 12), value)
    core = np.ones((2, 3), bool)
    monkeypatch.setattr(
        "ssta_model.paint_drop.load_cached",
        lambda folder, h: ({"pcs": pcs[:24], "core": core}, None, "weights"),
    )
    monkeypatch.setattr(
        "ssta_model.paint_drop.load_faces", lambda folder, h: {"core": core}
    )
    times = np.arange("1979-01", "1984-02", dtype="datetime64[M]")
    source = xr.Dataset(
        {"standardized_pc": (("time", "mode"), pcs)},
        coords={"time": times, "mode": np.arange(1, 13)},
        attrs={"hemisphere": hemisphere},
    )

    def opened(path):
        assert Path(path).name == f"{hemisphere}_pcs.nc"
        return source

    monkeypatch.setattr("ssta_model.paint_drop.xr.open_dataset", opened)
    monkeypatch.setattr("ssta_model.paint_drop.checksum", lambda path: hemisphere)
    data, _, _, record = load_inputs(Path("/fixture"), hemisphere, None, None)
    np.testing.assert_array_equal(data["pcs"], pcs)
    assert record["hemisphere"] == hemisphere
    source.attrs["hemisphere"] = "wrong"
    with pytest.raises(ValueError, match="hemisphere"):
        load_inputs(Path("/fixture"), hemisphere, None, None)


def test_snapshot_spool_matches_in_memory_float64_integration(tmp_path):
    shape = (3, 8)
    core = np.ones(shape, bool)
    data = dict(
        core=core,
        active=core,
        connectivity=WetFaces(core),
        area=np.ones(shape) * 10,
        H=np.ones(shape),
        east=np.ones(shape) * 1e-5,
        south=np.zeros(shape),
        pcs=np.zeros((24, 12)),
    )
    patch = np.zeros(shape, bool)
    patch[:, 2:4] = True
    times = np.array(["1979-02-01", "1979-02-02"], dtype="datetime64[s]")
    plain, a = integrate(data, {"core": core}, patch, times, variable=False)
    spool, b = integrate(
        data,
        {"core": core},
        patch,
        times,
        variable=False,
        spool=tmp_path / "snapshots.raw",
    )
    np.testing.assert_array_equal(spool, plain)
    assert spool.dtype == np.float64 and a == b


def test_area_and_volume_centroids_are_separate_diagnostics():
    field = np.ones((1, 2))
    lat = np.array([40.0])
    lon = np.array([0.0, 10.0])
    area = centroid(field, np.ones((1, 2)), lat, lon)
    volume = centroid(field, np.array([[1.0, 3.0]]), lat, lon)
    assert area["longitude"] == pytest.approx(5)
    assert volume["longitude"] > area["longitude"]
    assert volume["latitude"] > 40  # Spherical, not arithmetic latitude averaging.


def test_accuracy_comparison_reports_signal_and_full_core_separately():
    from ssta_model.analysis.paint_drop_accuracy import difference

    core = np.ones((2, 2), bool)
    data = dict(
        core=core,
        area=np.ones((2, 2)),
        latitude=np.array([40.0, 39.5]),
        longitude=np.array([0.0, 0.5]),
    )
    a = np.array([[1.0, 0.0], [0.0, 0.0]])
    b = np.array([[0.8, 0.0], [0.0, 0.0]])
    result = difference(a, b, data)
    assert result["whole_core_area_RMS_K"] == pytest.approx(0.1)
    assert result["signal_above_1e_6_K_union_area_RMS_K"] == pytest.approx(0.2)
    assert result["centroid_separation_km"] == pytest.approx(0)
