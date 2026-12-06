"""Dimensional fixed-basis application and strictly bounded version accounting."""

import hashlib

import numpy as np
import pytest
import xarray as xr

from ssta_model.f72_historical_forcing import F72Source
from ssta_model.historical_document_versions import (
    HISTORICAL,
    REVISION,
    verify_versioned_records,
)


def basis(tmp_path):
    coefficients = np.zeros((72, 2, 2))
    coefficients[0] = [[20, -40], [-10, 30]]
    coordinate = np.zeros((574, 72))
    coordinate[:, 0] = 0.02
    path = tmp_path / "basis.nc"
    xr.Dataset(
        {
            "flux_coefficient": (("mode", "component", "cell"), coefficients),
            "historical_coordinate": (("time", "mode"), coordinate),
        },
        coords={
            "mode": np.arange(1, 73),
            "component": ["turbulent", "Ekman"],
            "cell": [10, 12],
            "time": np.arange("1979-01", "2026-11", dtype="datetime64[M]").astype(
                "datetime64[ns]"
            ),
        },
        attrs={
            "representation": "F72",
            "coordinate_units": "K day-1",
            "coefficient_units": "W m-2 per coordinate unit",
        },
    ).to_netcdf(path)
    return path


def test_dimensional_source_and_zero(tmp_path):
    p = F72Source(basis(tmp_path), np.array([[True, False, True]]), 10)
    a, b = p(1)
    np.testing.assert_allclose(a[0, [0, 2]], [0.4, -0.8])
    np.testing.assert_allclose(b[0, [0, 2]], [-0.2, 0.6])
    assert np.isnan(a[0, 1])
    for field in p.sources(np.zeros(72)):
        np.testing.assert_array_equal(field[p.active], 0)
    with pytest.raises(ValueError):
        p(0)
    with pytest.raises(ValueError):
        p.sources(np.ones(71))


def test_wrong_hemisphere_and_units_rejected(tmp_path):
    path = basis(tmp_path)
    with pytest.raises(AssertionError):
        F72Source(path, np.array([[True, False, True]]), 0)
    with xr.open_dataset(path) as d:
        changed = d.load()
    changed.attrs["coordinate_units"] = "dimensionless"
    changed.to_netcdf(tmp_path / "wrong.nc")
    with pytest.raises(ValueError):
        F72Source(tmp_path / "wrong.nc", np.array([[True, False, True]]), 10)


def test_only_exact_document_versions_allowed(tmp_path, monkeypatch):
    path = "AGENTS.md"
    (tmp_path / path).write_bytes(b"authorized maintained document")
    current = hashlib.sha256((tmp_path / path).read_bytes()).hexdigest()
    versions = {
        path: {
            "historical_revision": REVISION,
            "historical_sha256": HISTORICAL[path],
            "current_sha256": current,
        }
    }
    import ssta_model.historical_document_versions as v

    # Controlled Git evidence: digest must still match the registered original.
    monkeypatch.setattr(v.subprocess, "check_output", lambda *a, **k: b"historical")
    with pytest.raises(ValueError, match="Historical evidence"):
        verify_versioned_records(tmp_path, {path: HISTORICAL[path]}, versions)
    with pytest.raises(ValueError, match="Protected/input"):
        verify_versioned_records(tmp_path, {path: "unknown historical hash"}, versions)
    versions[path]["current_sha256"] = "stale"
    with pytest.raises(ValueError, match="Protected/input"):
        verify_versioned_records(tmp_path, {path: HISTORICAL[path]}, versions)
    (tmp_path / "science.nc").write_bytes(b"changed science")
    versions["science.nc"] = versions[path]
    with pytest.raises(ValueError, match="Protected/input"):
        verify_versioned_records(tmp_path, {"science.nc": HISTORICAL[path]}, versions)


def test_exact_registered_document_substitution_passes(tmp_path, monkeypatch):
    import ssta_model.historical_document_versions as v

    original = b"controlled historical document bytes"
    old_digest = hashlib.sha256(original).hexdigest()
    monkeypatch.setitem(v.HISTORICAL, "AGENTS.md", old_digest)
    monkeypatch.setattr(v.subprocess, "check_output", lambda *args, **kwargs: original)
    live = tmp_path / "AGENTS.md"
    live.write_bytes(b"authorized maintained version")
    current = hashlib.sha256(live.read_bytes()).hexdigest()
    versions = {
        "AGENTS.md": {
            "historical_revision": REVISION,
            "historical_sha256": old_digest,
            "current_sha256": current,
        }
    }
    verify_versioned_records(tmp_path, {"AGENTS.md": old_digest}, versions)
    live.write_bytes(b"unrecorded subsequent edit")
    with pytest.raises(ValueError, match="Protected/input"):
        verify_versioned_records(tmp_path, {"AGENTS.md": old_digest}, versions)


def test_finite_response_retains_negative_covariance():
    from ssta_model.analysis.f72_response import response_identity

    x = np.tile(np.arange(60.0)[:, None], (1, 2))
    delta = -0.75 * x
    result = response_identity(
        x, delta, np.array([1.0, 3.0]), {"controlled": np.ones(2, bool)}
    )["controlled"]
    assert result["twice_signed_covariance_K2"] < 0
    np.testing.assert_allclose(result["resulting_variance_K2"], np.var(0.25 * x))
    assert result["increment_variance_K2"] > result["resulting_variance_K2"]
