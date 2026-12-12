"""Deterministic analytic spectra checks; never generates or integrates forcing."""

import numpy as np
import pytest

from ssta_model.analysis import long_reference as module


def test_known_one_sided_variance_and_signed_cross_spectrum():
    n = 120
    t = np.arange(n)
    x = np.column_stack([np.sin(2 * np.pi * t / 12), 2 * np.cos(2 * np.pi * t / 24)])
    area = np.array([1.0, 3.0])
    spectrum, maps = module.spectral_summary(x, area)
    assert spectrum["local_variance_K2"] == pytest.approx(0.125 + 1.5)
    result = module.cross_spectral_summary(x, -2 * x, area)
    assert result["local_signed_covariance_K2_day"] == pytest.approx(-2 * 1.625)
    assert sum(
        row["local_band_variance_K2"]
        for row in spectrum["bands"].values()
        if row["resolved"]
    ) == pytest.approx(spectrum["local_variance_K2"])


def test_unresolved_band_and_trend_are_not_hidden():
    x = np.arange(60, dtype=float)[:, None]
    primary, maps = module.spectral_summary(x, np.ones(1))
    trend, _ = module.spectral_summary(x, np.ones(1), True)
    assert primary["bands"]["longer_than7yr"]["resolved"] is False
    assert primary["bands"]["longer_than7yr"]["local_band_variance_K2"] is None
    assert np.isnan(maps["longer_than7yr"]).all()
    assert trend["local_variance_K2"] < 1e-20 and primary["local_variance_K2"] > 100


def test_actual_date_alignment_and_declared_record_lengths():
    idx = module.chosen_indices(np.datetime64("2008-02") + np.arange(60))
    assert idx[0] == 349 and idx[-1] == 408
    assert module.MONTHS[idx[0] - 1] + 1 == np.datetime64("2008-02")
    windows = module.model_windows()
    assert len(windows["full479"]) == 479 and len(windows["trailing30yr"]) == 360
    assert module.bands(np.fft.rfftfreq(479, d=1 / 12))["longer_than7yr"].sum() == 5


def test_ill_conditioned_temperature_eof_meets_original_guards_without_rank_loss():
    n = 80
    t = np.arange(n)
    amplitude = np.array([1.0, 0.2, 0.1, 0.02, 0.01, 1e-7, 1e-8, 1e-9])
    x = np.column_stack(
        [a * np.sin(2 * np.pi * (i + 1) * t / n) for i, a in enumerate(amplitude)]
    )
    result = module.stable_eof(x, np.ones(len(amplitude)))
    assert result["reconstruction_relative_error"] < 1e-10
    assert result["variance_closure_error_K2"] < 1e-11
    np.testing.assert_allclose(
        result["eigenvalues"][:5],
        amplitude[:5] ** 2 / (2 * len(amplitude)),
        rtol=2e-12,
        atol=1e-16,
    )
