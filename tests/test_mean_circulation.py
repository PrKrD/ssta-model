"""Analytical/native-grid checks for offline circulation and obduction closure."""

import numpy as np
import pytest

from ssta_model.analysis.circulation import (
    OMEGA,
    RADIUS,
    ekman_pumping,
    finite_volume_subduction,
    strict_periodic_interpolation,
    subduction,
)
from ssta_model.data.mean_circulation import (
    connected_budgets,
    obduction_damping,
    prepare,
)


def test_obduction_only_sign_dimensions_and_missing_support():
    su = np.array([-1e-6, 0, 1e-6, np.nan, -1e-6, -1e-6])
    h = np.array([100, 100, 100, 100, 0, np.nan])
    lam, time = obduction_damping(su, h)
    np.testing.assert_allclose(lam[:3], [1e-8, 0, 0])
    assert time[0] == pytest.approx(1e8)  # seconds, never m/year as m/s
    assert np.isnan(time[1:]).all() and np.isnan(lam[3:]).all()
    gamma = 1025 * 3990 * h[0] * lam[0]
    assert gamma == pytest.approx(4.08975)  # W m^-2 K^-1
    total = subduction(np.array([1e-6]), np.array([2e-6]))
    assert total[0] == -1e-6


def test_native_quarter_degree_ekman_transport_and_zero_wind():
    lat, lon = np.arange(25, 26.01, 0.25), np.arange(0, 360, 0.25)
    zero = np.zeros((len(lat), len(lon)))
    mx, my, w = ekman_pumping(
        zero, zero, lat, lon, ocean=np.ones_like(zero, dtype=bool)
    )
    assert np.all(mx == 0) and np.all(my == 0)
    assert np.all(w[1:-1] == 0)
    mx, my, _ = ekman_pumping(zero + 0.1, zero + 0.2, lat, lon)
    f = 2 * OMEGA * np.sin(np.deg2rad(lat))[:, None]
    np.testing.assert_allclose(mx, 0.2 / (1025 * f) * np.ones_like(zero))
    np.testing.assert_allclose(my, -0.1 / (1025 * f) * np.ones_like(zero))


def test_exact_half_degree_nodes_and_quarter_degree_interpolation():
    lat = np.arange(25, 28, 0.5)
    lon = np.arange(-180, 180, 0.5)
    a = lat[:, None] + np.cos(np.deg2rad(lon))[None]
    np.testing.assert_allclose(
        strict_periodic_interpolation(a, lat, lon, lat, lon), a, atol=1e-12
    )
    result = strict_periodic_interpolation(a, lat, lon, [25.25], [-179.75, 179.75, 180])
    assert result[0, 0] == pytest.approx(np.mean(a[:2, :2]))
    assert result[0, 1] == pytest.approx(np.mean(a[:2, [-1, 0]]))
    assert result[0, 2] == pytest.approx(np.mean(a[:2, 0]))
    a[0, 0] = np.nan
    assert np.isnan(strict_periodic_interpolation(a, lat, lon, [25.25], [179.75])[0, 0])
    assert np.isnan(strict_periodic_interpolation(a, lat, lon, [24.75], [0])).all()


def test_native_shared_face_gradient_sign_and_connected_budgets():
    lat, lon = np.arange(25, 29.01, 0.25), np.arange(0, 360, 0.25)
    a = np.ones((len(lat), len(lon)))
    h = a * (100 + 10 * np.sin(np.deg2rad(lon)))
    rate, area, _, faces = finite_volume_subduction(
        h, a * 0.2, a * 0, lat, lon, a == 1, return_faces=True
    )
    exact = (
        -0.2
        * 10
        * np.cos(np.deg2rad(lon))[None]
        / (RADIUS * np.cos(np.deg2rad(lat))[:, None])
    )
    np.testing.assert_allclose(rate[1:-1], exact[1:-1], rtol=5e-6, atol=1e-18)
    _, budgets = connected_budgets(rate, area, faces)
    assert len(budgets) == 1
    assert abs(budgets[0]["residual_m3_s"]) < budgets[0]["tolerance_m3_s"]
    constant, _, _ = finite_volume_subduction(a * 100, a * 0.2, a * 0, lat, lon, a == 1)
    np.testing.assert_equal(constant[1:-1], 0)
    zero, _, _ = finite_volume_subduction(h, a * 0, a * 0, lat, lon, a == 1)
    np.testing.assert_equal(zero[1:-1], 0)


def test_periodic_connected_region_and_coast_vs_unknown_ocean():
    lat, lon = np.arange(25.0, 30.0), np.arange(0, 360, 45.0)
    a = np.ones((len(lat), len(lon)))
    ocean = np.zeros_like(a, dtype=bool)
    ocean[:, [0, -1]] = True
    rate, area, _, faces = finite_volume_subduction(
        a * 100, a * 0.2, a * 0, lat, lon, ocean, return_faces=True
    )
    _, budgets = connected_budgets(rate, area, faces)
    assert len(budgets) == 1  # seam-connected columns, not two separate oceans
    u = a * 0.2
    u[2, 0] = np.nan
    missing, _, _ = finite_volume_subduction(a * 100, u, a * 0, lat, lon, ocean)
    assert np.isnan(missing[2, -1])  # missing ocean neighbour is never zero coast flux
    assert np.isfinite(rate[2, -1])


def test_refuse_existing_product_before_reading_or_writing_inputs(tmp_path):
    candidate = tmp_path / "candidate.nc"
    candidate.write_text("protected")
    with pytest.raises(FileExistsError):
        prepare("absent", "absent", candidate, tmp_path / "diagnostics", "absent")
    assert candidate.read_text() == "protected"


def test_primary_climatology_period_and_missing_support(tmp_path):
    import xarray as xr

    from ssta_model.data.mean_circulation import wind_climatology

    dates = np.arange(np.datetime64("1979-01"), np.datetime64("2026-11")).astype(
        "datetime64[ns]"
    )
    a = np.ones((len(dates), 3, 4), dtype="f4")
    a[564:] = 1000  # explicitly excluded 2026 months
    b = a.copy()
    b[5, 1, 2] = np.nan
    attrs = {"units": "N m**-2", "GRIB_dataType": "fc", "GRIB_stepType": "avgad"}
    ds = xr.Dataset(
        {
            "avg_iews": (
                ("valid_time", "latitude", "longitude"),
                a,
                {**attrs, "GRIB_paramId": 235041},
            ),
            "avg_inss": (
                ("valid_time", "latitude", "longitude"),
                b,
                {**attrs, "GRIB_paramId": 235042},
            ),
        },
        coords={
            "valid_time": dates,
            "latitude": [25.0, 25.25, 25.5],
            "longitude": [0.0, 0.25, 0.5, 0.75],
        },
    )
    path = tmp_path / "rates.nc"
    ds.to_netcdf(path)
    (tx, ty), _, _, meta = wind_climatology(path)
    np.testing.assert_equal(tx, 1)
    assert np.isnan(ty[1, 2]) and ty[0, 0] == 1
    assert meta["samples"] == 564 and meta["last_month"] == "2025-12"


@pytest.mark.parametrize("duplicate", [False, True])
def test_climatology_requires_complete_unique_months(tmp_path, duplicate):
    import xarray as xr

    from ssta_model.data.mean_circulation import wind_climatology

    dates = np.arange(np.datetime64("1979-01"), np.datetime64("2026-01")).astype(
        "datetime64[ns]"
    )
    if duplicate:
        dates = np.insert(dates, 5, dates[5])
    else:
        dates = np.delete(dates, 5)
    path = tmp_path / "bad.nc"
    xr.Dataset(coords={"valid_time": dates}).to_netcdf(path)
    with pytest.raises(ValueError, match="complete unique"):
        wind_climatology(path)
