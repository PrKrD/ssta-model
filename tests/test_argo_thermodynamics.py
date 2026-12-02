"""Small TEOS-10 checks, independent of the large observational files."""

import numpy as np
import pytest
import xarray as xr

from ssta_model.data.argo_fixed_layer import (
    aggregate_quadrature,
    apply_vertical,
    climatology,
)
from ssta_model.data.argo_thermodynamics import (
    aligned_historical_sources,
    complete_support,
    potential_temperature,
)


def test_GSW_published_potential_temperature_example():
    gsw = pytest.importorskip("gsw")
    SA = np.array([34.7118, 34.8915, 35.0256, 34.8472, 34.7366, 34.7324])
    t = np.array([28.7856, 28.4329, 22.8103, 10.2600, 6.8863, 4.4036])
    p = np.array([10, 50, 125, 250, 600, 1000])
    expected = [
        28.783196819670632,
        28.420983342398962,
        22.784930399117108,
        10.230523661095731,
        6.829230224409661,
        4.324510571845719,
    ]
    np.testing.assert_allclose(gsw.pt0_from_t(SA, t, p), expected, rtol=0, atol=2e-12)
    # Release-distributed official check casts match this C-backed release;
    # archived pure-Python documentation has different reference values.
    from pathlib import Path

    reference_path = Path(gsw.__file__).parent / "tests/gsw_cv_v3_0.npz"
    with np.load(reference_path) as cv:
        actual = gsw.SA_from_SP(
            cv["SP_chck_cast"],
            cv["p_chck_cast"],
            cv["long_chck_cast"],
            cv["lat_chck_cast"],
        )
        np.testing.assert_allclose(
            actual, cv["SA_from_SP"], atol=float(cv["SA_from_SP_ca"]), rtol=0
        )


def test_zero_pressure_identity_and_invalid_salinity_rejection():
    pytest.importorskip("gsw")
    t = np.array([15.0, 10.0, 9.0, 8.0, 7.0])
    sp = np.array([35.0, -1.0, np.nan, 34.0, 35.0])
    theta, sa, valid = potential_temperature(t, sp, [0, 0, 0, np.nan, 0], -30, 40)
    np.testing.assert_allclose(theta[[0, 4]], t[[0, 4]], atol=1e-13)
    assert np.isnan(theta[1:4]).all() and np.isnan(sa[1:4]).all()
    assert not valid[1:4].any()


def test_missing_required_salinity_invalidates_fixed_footprint():
    required = np.array([[True, True], [True, False], [False, False]])
    valid = np.ones((2, 3, 2), bool)
    valid[0, 1, 0] = False
    valid[1, 2, 1] = False
    np.testing.assert_array_equal(complete_support(valid, required), [False, True])


def test_conversion_precedes_integration_and_calendar_subtraction():
    pytest.importorskip("gsw")
    z = np.array([[0.0], [500.0], [1000.0]])
    weights = aggregate_quadrature(
        np.array([0, 0]), np.array([1.0, 3.0]), np.array([500.0, 1000.0]), z
    )
    t = np.array([[25.0], [10.0], [4.0]])
    theta, _, _ = potential_temperature(t, 35, z, -30, 40)
    correct = apply_vertical(theta, weights)
    wrong, _, _ = potential_temperature(apply_vertical(t, weights), 35, 500, -30, 40)
    assert abs(correct - wrong) > 1e-3
    anomaly = np.tile(np.arange(12) / 10, 3)[:, None] + np.arange(36)[:, None] / 100
    source = 15 + anomaly
    pressure = np.array([700.0])
    theta, _, _ = potential_temperature(source, 35, pressure, -30, 40)
    wrong_anomaly, _, _ = potential_temperature(anomaly, 35, pressure, -30, 40)
    assert np.max(abs((theta - source) - (wrong_anomaly - anomaly))) > 1e-3
    months = np.arange(
        np.datetime64("2004-01"), np.datetime64("2007-01"), dtype="datetime64[M]"
    )
    _, _, a = climatology(source, months, np.ones(36, bool), 3)
    _, _, b = climatology(theta, months, np.ones(36, bool), 3)
    _, _, correction = climatology(theta - source, months, np.ones(36, bool), 3)
    np.testing.assert_allclose(b - a, correction, atol=8e-15)
    assert np.max(abs(correction)) > 0


def sources():
    coords = {
        k: xr.DataArray(v, dims=k, attrs=a)
        for k, v, a in [
            ("TIME", [0.5, 1.5], {"units": "months since 2004-01-01 00:00:00"}),
            ("PRESSURE", [2.5, 10], {"units": "dbar", "positive": "down"}),
            ("LATITUDE", [40.5], {"units": "degrees_north"}),
            ("LONGITUDE", [20.5], {"units": "degrees_east"}),
        ]
    }
    datasets = []
    for kind, unit in [
        ("TEMPERATURE", "degree celcius (ITS-90)"),
        ("SALINITY", "Practical Salinity Scale 78"),
    ]:
        d = xr.Dataset(coords=coords)
        for suffix, dims in [
            ("MEAN", ("PRESSURE", "LATITUDE", "LONGITUDE")),
            ("ANOMALY", ("TIME", "PRESSURE", "LATITUDE", "LONGITUDE")),
        ]:
            d[f"ARGO_{kind}_{suffix}"] = xr.DataArray(
                np.ones(tuple(len(coords[k]) for k in dims)),
                dims=dims,
                attrs={"units": unit, "long_name": "Jan 2004 - Dec 2018 reference"},
            )
        datasets.append(d)
    return datasets


def test_exact_alignment_and_reference_conventions():
    t, s = sources()
    assert aligned_historical_sources(t, s)
    for key in ["TIME", "PRESSURE", "LATITUDE", "LONGITUDE"]:
        changed = s.assign_coords({key: s[key] + 0.01})
        with pytest.raises(ValueError):
            aligned_historical_sources(t, changed)
    s.ARGO_SALINITY_MEAN.attrs["units"] = "g/kg"
    with pytest.raises(ValueError):
        aligned_historical_sources(t, s)
