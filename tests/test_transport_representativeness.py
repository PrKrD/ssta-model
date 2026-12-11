import numpy as np
import pytest

from ssta_model.analysis.transport_representativeness import (
    covariance_matrix,
    decompose_error,
    omit_evaluated_transport,
    trapezoid,
)


def test_omission_signed_covariance_identity():
    x = np.arange(12.0)[:, None] * np.array([[1.0, 2.0]])
    a = -0.8 * x
    e = 0.1 * x
    r = x - a - e
    no_a, no_pair = omit_evaluated_transport(r, a, e)
    np.testing.assert_allclose(no_a, x - e)
    np.testing.assert_allclose(no_pair, x)
    c = covariance_matrix(np.stack([r, a]), np.arange(1, 13.0), np.array([1.0, 3.0]))
    assert c[0, 1] < 0
    w = np.arange(1, 13.0)
    w = w / w.sum()
    ar = np.array([0.25, 0.75])
    var = (w @ ((no_a - w @ no_a) ** 2)) @ ar
    np.testing.assert_allclose(var, c.sum())


def test_spatial_temporal_error_separate_at_same_nodes():
    native = np.array([[1.0], [3.0], [5.0]])
    lifted = native + 0.2
    actual = np.array([[1.8], [4.1]])
    q = trapezoid(native, [29.0, 31.0])
    p = trapezoid(lifted, [29.0, 31.0])
    spatial, temporal, total = decompose_error(q, p, actual)
    np.testing.assert_allclose(spatial, 0.2)
    np.testing.assert_allclose(temporal, [[0.2], [-0.1]])
    np.testing.assert_allclose(total, [[0.4], [0.1]])
    with pytest.raises(ValueError):
        trapezoid(native, [30.0])


def test_unknown_support_never_imputed():
    native = np.array([[1.0, np.nan]])
    lifted = np.array([[2.0, np.nan]])
    actual = np.array([[0.5, np.nan]])
    for x in decompose_error(native, lifted, actual):
        assert np.isnan(x[0, 1])
    with pytest.raises(ValueError):
        covariance_matrix(np.array([native]), [1.0], [1.0, 1.0])


def test_one_analytic_gradient_resolution_case():
    from ssta_model.analysis.transport_representativeness import (
        analytic_gradient_resolution,
    )

    result = analytic_gradient_resolution()
    assert (
        result["0.5"]["relative_east_gradient_L2_error"]
        < result["1.0"]["relative_east_gradient_L2_error"] / 3.9
    )


def test_roundtrip_mean_can_hide_native_reconstruction_loss():
    R = np.array([[0.5, 0.5]])
    P = np.array([[1.0], [1.0]])
    native = np.array([1.0, -1.0])
    lifted = P @ (R @ native)
    error = lifted - native
    np.testing.assert_allclose(R @ error, 0)
    np.testing.assert_allclose(R @ (error * error), 1)


def test_scientific_paths_not_exempted_by_document_versions(tmp_path, monkeypatch):
    import hashlib

    import ssta_model.transport_representativeness as experiment
    from ssta_model.data.prepare import checksum

    path = "docs/model_data_and_process_provenance.md"
    file = tmp_path / path
    file.parent.mkdir()
    file.write_bytes(b"authorized maintained bytes")
    old = b"exact predecessor"
    digest = hashlib.sha256(old).hexdigest()
    versions = {
        path: {
            "current_sha256": checksum(file),
            "authorized_predecessors": [
                {
                    "revision": "5808f42f622daf477425f25125b00c98b3657066",
                    "sha256": digest,
                }
            ],
        }
    }
    monkeypatch.setattr(experiment, "final_document_versions", lambda root: versions)
    monkeypatch.setattr(
        experiment.subprocess, "check_output", lambda *args, **kwargs: old
    )
    experiment.verify_documents(tmp_path, {path: digest}, versions)
    with pytest.raises(ValueError):
        experiment.verify_documents(
            tmp_path, {path: "unknown historical hash"}, versions
        )
    (tmp_path / "data.nc").write_bytes(b"changed science")
    with pytest.raises(ValueError, match="Protected input"):
        experiment.verify_documents(tmp_path, {"data.nc": digest}, versions)
