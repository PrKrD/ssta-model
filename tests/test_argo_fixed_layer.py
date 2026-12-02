"""Controlled temperature-only integration, geometry and seasonal tests."""

import ast
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model.data.argo_fixed_layer import (
    aggregate_quadrature,
    apply_vertical,
    climatology,
    monthly_coordinates,
    normalise_source,
    pressure_depth,
    spherical_overlaps,
    supported_depth,
    vertical_weights,
)


def average(profile, H, z=(2, 10, 20, 30)):
    h = np.atleast_1d(H).astype(float)
    d = np.broadcast_to(np.asarray(z, float)[:, None], (len(z), len(h)))
    t = np.broadcast_to(np.asarray(profile, float)[:, None], d.shape)
    return apply_vertical(t, vertical_weights(d, h))


def test_constant_profiles_independent_of_H():
    np.testing.assert_allclose(average([7, 7, 7, 7], [1, 2, 7, 10, 17, 30]), 7)


def test_linear_profile_includes_constant_surface_approximation():
    H = np.array([2, 7, 10, 17, 30])
    z = np.array([2, 10, 20, 30])
    T0, slope = 11, -0.3
    expected = T0 + slope * H / 2 + slope * z[0] ** 2 / (2 * H)
    np.testing.assert_allclose(average(T0 + slope * z, H), expected, atol=1e-14)


def test_piecewise_profile_and_exact_endpoint():
    np.testing.assert_allclose(
        average([10, 10, 0, 20], [10, 15, 20, 25]),
        [10, (100 + 37.5) / 15, 150 / 20, (150 + 25) / 25],
    )


@pytest.mark.parametrize("H", [0, -1, np.nan, 31, np.inf])
def test_invalid_or_unsupported_H(H):
    assert np.isnan(average([1, 2, 3, 4], H)).all()


def test_missing_below_H_is_allowed_but_required_samples_are_not():
    assert np.isfinite(average([1, 2, np.nan, np.nan], 10)).all()
    assert np.isnan(average([1, 2, np.nan, 4], 15)).all()
    assert np.isnan(average([1, np.nan, 3, 4], 25)).all()
    assert np.isnan(average([np.nan, 2, 3, 4], 1)).all()
    assert np.isfinite(average([1, np.nan, np.nan, np.nan], 1)).all()
    np.testing.assert_array_equal(
        supported_depth(
            np.array([[1, 1], [2, np.nan], [np.nan, 3]]),
            np.array([[2, 2], [10, 10], [20, 20]]),
        ),
        [10, 2],
    )


def test_depth_order_and_latitude_dependence():
    pytest.importorskip("gsw")
    with pytest.raises(ValueError):
        vertical_weights(np.array([[1], [0]]), np.array([1]))
    d = pressure_depth([2.5, 100, 1000], [0, 60])
    assert np.all(np.diff(d, axis=0) > 0)
    assert d[-1, 0] > d[-1, 1]
    assert not np.allclose(d[:, 0], [2.5, 100, 1000])


def test_subgrid_volume_operator_is_not_mean_H_operator():
    z = np.array([[0], [10], [20]], float)
    weights = aggregate_quadrature(
        np.array([0, 0]), np.array([1.0, 3.0]), np.array([10.0, 20.0]), z
    )
    primary = apply_vertical(z, weights)
    secondary = apply_vertical(z, vertical_weights(z, np.array([17.5])))
    np.testing.assert_allclose(primary, [650 / 70])
    np.testing.assert_allclose(secondary, [8.75])
    assert abs(primary - secondary) > 0.5


def test_cyclic_overlap_conserves_actual_area_and_excludes_land():
    target_lon = np.arange(-179.5, 180)
    row, col, area = spherical_overlaps(
        np.array([40.0]),
        np.array([0.0, 180.0]),
        np.array([[8.0, 16.0]]),
        np.array([[True, False]]),
        np.array([39.5, 40.5]),
        target_lon,
    )
    assert area.sum() == pytest.approx(8)
    assert set(col) == {0}
    assert set(row % 360) == {179, 180}
    _, _, area = spherical_overlaps(
        np.array([40.0]),
        np.array([180.0]),
        np.array([[16.0]]),
        np.array([[True]]),
        np.array([39.5, 40.5]),
        target_lon,
    )
    assert area.sum() == pytest.approx(16)


def test_verified_calendar_and_reference_subtraction_preserve_trend():
    c = xr.DataArray(
        np.arange(36) + 0.5,
        dims="TIME",
        attrs={"units": "months since 2004-01-01 00:00:00"},
    )
    months, t, b = monthly_coordinates(c)
    assert str(months[0]) == "2004-01" and str(months[-1]) == "2006-12"
    assert np.all((t > b[:, 0]) & (t < b[:, 1]))
    source = (np.arange(36) * 0.1 + np.tile(np.arange(12), 3))[:, None]
    m, count, anomaly = climatology(source, months, np.ones(36, bool), 3)
    assert np.all(count == 3)
    for month in range(12):
        assert abs(anomaly[month::12].mean()) < 1e-14
    assert anomaly[-1, 0] > anomaly[0, 0]
    for offsets in [[0.5, 0.5], [0.5, 2.5], [1.0, 2.0]]:
        with pytest.raises(ValueError):
            monthly_coordinates(c.isel(TIME=slice(0, 2)).copy(data=offsets))
    # Any fixed spatial reference cancels with identical support and linearity.
    _, _, shifted = climatology(source + 123.4, months, np.ones(36, bool), 3)
    np.testing.assert_allclose(shifted, anomaly, atol=3e-14)
    _, _, sensitive = climatology(source, months, np.arange(36) >= 12, 2)
    for month in range(12):
        assert abs(sensitive[12 + month :: 12].mean()) < 1e-14


def test_named_axis_orientation_and_longitude_seam():
    ds = xr.Dataset(
        {
            "ARGO_TEMPERATURE_MEAN": (
                ("LONGITUDE", "PRESSURE", "LATITUDE"),
                np.ones((360, 2, 2)),
            ),
            "ARGO_TEMPERATURE_ANOMALY": (
                ("TIME", "LATITUDE", "PRESSURE", "LONGITUDE"),
                np.ones((1, 2, 2, 360)),
            ),
        },
        coords={
            "LONGITUDE": np.arange(20.5, 380),
            "LATITUDE": [40.5, 39.5],
            "PRESSURE": xr.DataArray(
                [10.0, 2.5],
                dims="PRESSURE",
                attrs={"units": "dbar", "positive": "down"},
            ),
            "TIME": [0.5],
        },
    )
    result = normalise_source(ds)
    np.testing.assert_array_equal(result.LATITUDE, [39.5, 40.5])
    assert result.LONGITUDE[0] == -179.5 and result.PRESSURE[0] == 2.5


def test_agrees_with_partner_function_on_controlled_supported_profiles():
    path = Path(__file__).parents[1] / "data/raw/Week4_video_deseasonalised.py"
    if not path.exists():
        pytest.skip("Optional read-only partner source not present in CI")
    tree = ast.parse(path.read_text())
    function = next(
        n
        for n in tree.body
        if isinstance(n, ast.FunctionDef) and n.name == "average_to_H"
    )
    scope = {"np": np}
    exec(
        compile(ast.Module(body=[function], type_ignores=[]), str(path), "exec"), scope
    )
    depths = np.array([[2.0], [10.0], [20.0], [30.0]])
    H = np.array([[7.0, 17.0]])
    profile = np.array([[[10.0, 9.0]], [[8.0, 7.0]], [[5.0, 4.0]], [[2.0, 1.0]]])
    actual = apply_vertical(
        profile.reshape(4, 2),
        vertical_weights(np.broadcast_to(depths, (4, 2)), H.ravel()),
    )
    np.testing.assert_allclose(
        actual, scope["average_to_H"](profile, depths, H).ravel()
    )


def test_saved_calendar_bounds_share_coordinate_encoding(tmp_path):
    import netCDF4

    from ssta_model.argo_observations import write_dataset

    c = xr.DataArray(
        [0.5, 1.5], dims="TIME", attrs={"units": "months since 2004-01-01 00:00:00"}
    )
    _, t, b = monthly_coordinates(c)
    ds = xr.Dataset(
        {"time_bounds": (("time", "bounds"), b), "value": ("time", [1.0, 2.0])},
        coords={"time": t},
    )
    ds.time.attrs["bounds"] = "time_bounds"
    path = tmp_path / "observations.nc"
    write_dataset(ds, path)
    with netCDF4.Dataset(path) as d:
        # CF bounds may inherit matching units/calendar from the time axis.
        assert d["time"].units == getattr(d["time_bounds"], "units", d["time"].units)
        assert d["time"].calendar == getattr(
            d["time_bounds"], "calendar", d["time"].calendar
        )
    with xr.open_dataset(path) as d:
        np.testing.assert_array_equal(d.time.values, t.astype("datetime64[ns]"))
        np.testing.assert_array_equal(d.time_bounds.values, b.astype("datetime64[ns]"))


def test_hemisphere_statistics_include_partial_boundary_footprints():
    from ssta_model.argo_observations import diagnostics

    lat = np.array([-20.5, -19.5, 19.5, 20.5])
    lon = np.array([0.5])
    n = 4
    geometry = {
        "total_area": np.ones(n),
        "original_active_area": 4.0,
        "native": {"north": {"active_area_m2": 2.0}, "south": {"active_area_m2": 2.0}},
    }
    a = np.array([[1.0, 2.0, 3.0, 4.0], [-1.0, -2.0, -3.0, -4.0]])
    r = diagnostics(
        np.array(["2004-01", "2004-02"], dtype="datetime64[M]"),
        lat,
        lon,
        geometry,
        np.ones(n, bool),
        a,
        a,
        a,
        a,
        np.tile(a[:1], (12, 1)),
        np.tile(a[:1], (12, 1)),
        np.ones((2, n)),
        np.ones((2, n)),
        np.ones((2, n), bool),
    )
    for row in r["monthly"]:
        assert (
            row["north"]["area_m2"] + row["south"]["area_m2"]
            == row["modeled_extratropics"]["area_m2"]
        )
        assert row["north"]["cells"] == 2 and row["south"]["cells"] == 2
