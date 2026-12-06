import numpy as np
import pytest
from scipy.sparse import csr_matrix

from ssta_model.analysis.observed_heat_budget import (
    align_monthly,
    intervals,
    lift_operator,
    longer_intervals,
    residual,
    strict_apply,
)


def test_real_calendar_and_forcing_alignment():
    edges = np.array(
        ["2008-01-01", "2008-02-01", "2008-03-01", "2008-04-01"], dtype="datetime64[ns]"
    )
    bounds = np.stack([edges[:-1], edges[1:]], axis=1)
    mid = edges[:-1] + np.diff(edges) / 2
    days, w = intervals(mid, bounds)
    np.testing.assert_allclose(days, [30.0, 30.0])
    x = np.array([[1.0], [3.0], [5.0]])
    np.testing.assert_allclose(
        align_monthly(x, w)[:, 0], [(31 + 29 * 3) / 60, (29 * 3 + 31 * 5) / 60]
    )
    with pytest.raises(ValueError):
        intervals(mid + np.timedelta64(1, "D"), bounds)


def test_volume_lift_constant_and_missing_support():
    W = csr_matrix([[1.0, 3.0, 0.0], [0.0, 1.0, 5.0]])
    P, complete, covered = lift_operator(W, np.array([1.0, 4.0, 6.0]))
    np.testing.assert_allclose(P @ np.ones(2), 1)
    np.testing.assert_array_equal(complete, [True, True, False])
    x = np.array([[2.0, 6.0]])
    mapped = strict_apply(P, x)
    np.testing.assert_allclose(mapped @ covered, x @ np.array([4.0, 6.0]))
    bad = strict_apply(P, np.array([[np.nan, 6.0]]))
    assert np.isnan(bad[0, :2]).all() and bad[0, 2] == 6


def test_integrals_and_signed_residual():
    days = np.array([30.0, 29.0, 31.0, 30.0])
    q = np.array([[1.0], [-2.0], [3.0], [4.0]])
    y, dt, start = longer_intervals(q, days)
    np.testing.assert_allclose(y[:, 0] * dt, [30 - 58 + 93])
    observed = np.array([[0.02], [-0.01]])
    terms = np.array([[[0.03], [0.02]], [[-0.02], [0.01]]])
    r = residual(observed, terms)
    np.testing.assert_allclose(r[:, 0], [0.01, -0.04])


def test_missing_budget_terms_do_not_become_zero():
    observed = np.array([[0.02, 0.03]])
    terms = np.array([[[0.01, np.nan]]])
    result = residual(observed, terms)
    assert result[0, 0] == 0.01
    assert np.isnan(result[0, 1])


def test_midpoint_linear_tendency_and_heat_units():
    edges = np.arange("2007-12", "2008-05", dtype="datetime64[M]").astype(
        "datetime64[ns]"
    )
    bounds = np.stack([edges[:-1], edges[1:]], axis=1)
    t = edges[:-1] + np.diff(edges) / 2
    dt, _ = intervals(t, bounds)
    elapsed = (t - t[0]) / np.timedelta64(1, "D")
    theta = 0.01 * elapsed
    np.testing.assert_allclose(np.diff(theta) / dt, 0.01)
    rho_cp = 1025.0 * 3990.0
    H = 100.0
    volume = 2.0e6 * H
    tendency = -10.0 * 86400 / (rho_cp * H)
    np.testing.assert_allclose(tendency * rho_cp * volume / 86400, -10.0 * 2.0e6)


def test_exact_document_predecessors_do_not_exempt_science(tmp_path, monkeypatch):
    import hashlib

    import ssta_model.observed_budget_diagnosis as experiment
    from ssta_model.data.prepare import checksum

    name = "docs/model_data_and_process_provenance.md"
    file = tmp_path / name
    file.parent.mkdir()
    file.write_bytes(b"authorized maintained document")
    original = b"exact historical document"
    expected = hashlib.sha256(original).hexdigest()
    approved = {
        name: {
            "current_sha256": checksum(file),
            "authorized_predecessors": [
                {
                    "revision": "857309cbdfe137950e76641838ee6c194b260eae",
                    "sha256": expected,
                }
            ],
        }
    }
    monkeypatch.setattr(experiment, "final_document_versions", lambda root: approved)
    monkeypatch.setattr(
        experiment.subprocess, "check_output", lambda *args, **kwargs: original
    )
    experiment.verify_inherited(tmp_path, {name: expected}, approved)
    with pytest.raises(ValueError):
        experiment.verify_inherited(tmp_path, {name: "unregistered hash"}, approved)
    science = tmp_path / "science.nc"
    science.write_bytes(b"changed result")
    with pytest.raises(ValueError, match="Protected input"):
        experiment.verify_inherited(tmp_path, {"science.nc": expected}, approved)
    file.write_bytes(b"unrecorded later edit")
    with pytest.raises(ValueError, match="Protected input"):
        experiment.verify_inherited(tmp_path, {name: expected}, approved)
