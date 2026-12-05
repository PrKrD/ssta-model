"""Training isolation, exact joint weighting, spectral normalization and units."""

import numpy as np
import pytest

from ssta_model.analysis.forcing_representation import (
    band_masks,
    calendar_transform,
    channel_grams,
    eof_factors,
    gram_metrics,
    monthly_spectra,
    pressure_factors,
    slab_gain,
    temporal_map,
)


def fixture():
    rng = np.random.default_rng(83)
    months = np.datetime64("2000-01", "M") + np.arange(96)
    y = rng.normal(size=(2, 96, 7))
    area = np.array([1.0, 2.0, 3.0, 5.0, 7.0, 11.0, 13.0])
    train = np.arange(72)
    return rng, months, y, area, train


def test_exact_joint_gram_matches_weighted_svd_projection():
    _, months, y, area, train = fixture()
    c = calendar_transform(months, train)
    g = channel_grams(y, area)
    left, right, meta = eof_factors(g[0] + g[1], c, train, 5)
    w = np.tile(np.sqrt(area / area.sum()), 2)
    matrix = np.concatenate(y, axis=1)
    target = c @ matrix
    _, _, vt = np.linalg.svd(
        (target[train] - target[train].mean(0)) * w, full_matrices=False
    )
    direct = ((target * w) @ vt[:5].T @ vt[:5]) / w
    np.testing.assert_allclose(left @ right @ matrix, direct, atol=2e-12)
    np.testing.assert_allclose(
        (right @ matrix * w) @ (right @ matrix * w).T, np.eye(5), atol=2e-12
    )
    assert meta["weighted_orthogonality_max_error"] < 1e-12


def test_training_climate_and_joint_basis_ignore_heldout_heating_changes():
    rng, months, y, area, train = fixture()
    c = calendar_transform(months, train)
    pc = rng.normal(size=(96, 4))
    p = pressure_factors(pc, c, train)
    z = c - temporal_map(p, np.arange(96))
    matrices = []
    for modified in [False, True]:
        yy = y.copy()
        if modified:
            yy[:, 72:] += 500 * rng.normal(size=yy[:, 72:].shape)
        gram = channel_grams(yy, area)
        _, right, meta = eof_factors(gram[0] + gram[1], z, train, 5)
        assert np.all(right[:, 72:] == 0)
        pattern = right @ np.concatenate(yy, axis=1)
        matrices.append((pattern.T @ pattern, meta["eigenvalues"]))
        np.testing.assert_allclose((c @ yy[0])[train], (c @ y[0])[train])
    for a, b in zip(*matrices):
        np.testing.assert_allclose(a, b, atol=2e-10, rtol=2e-10)


def test_pressure_projection_is_original_intercept_free_OLS():
    rng, months, y, _, train = fixture()
    c = calendar_transform(months, train)
    pc = rng.normal(size=(96, 4))
    left, right = pressure_factors(pc, c, train)
    expected = pc @ np.linalg.lstsq(pc[train], (c @ y[0])[train], rcond=None)[0]
    np.testing.assert_allclose(left @ right @ y[0], expected, atol=2e-14)
    np.testing.assert_array_equal((left @ right) @ np.zeros_like(y[0]), 0)


def test_gram_moments_keep_bias_and_signed_residual_covariance():
    _, months, y, area, train = fixture()
    c = calendar_transform(months, train)
    g = channel_grams(y, area)
    _, right, _ = eof_factors(g[0] + g[1], c, train, 5)
    left = c @ (g[0] + g[1]) @ right.T
    rows = np.arange(72, 96)
    t, p = c[rows], left[rows] @ right
    r = gram_metrics(g[0], t, p, y[0] @ (area / area.sum()))
    truth, pred = t @ y[0], p @ y[0]
    np.testing.assert_allclose(
        r["MSE"], np.average(np.mean((truth - pred) ** 2, 0), weights=area)
    )
    np.testing.assert_allclose(
        r["bias"], np.average((pred - truth).mean(0), weights=area)
    )
    a, b = pred - pred.mean(0), truth - pred - (truth - pred).mean(0)
    np.testing.assert_allclose(
        r["reconstruction_residual_covariance"],
        np.average(np.mean(a * b, 0), weights=area),
    )
    assert abs(r["bias"]) > 1e-3


def test_physical_tendency_norm_prioritizes_shallow_H_without_standardization():
    t = np.arange(48)
    flux = np.array([np.sin(2 * np.pi * t / 12), np.cos(2 * np.pi * t / 6)]).T
    h = np.array([10.0, 100.0])
    f = flux * 86400 / (1025 * 3990 * h)
    y = np.stack([f, np.zeros_like(f)])
    area = np.ones(2)
    g = channel_grams(y, area)[0]
    np.testing.assert_allclose(
        np.trace(g) / 48, 0.5 * (0.5 * (86400 / (1025 * 3990 * h)) ** 2).sum()
    )
    qg = channel_grams(y, area * (1025 * 3990 * h / 86400) ** 2)[0]
    # Flux norm uses a fixed H² multiplier; it is not the same geometry-normalized
    # tendency norm. Recover its original area normalization explicitly.
    qg *= np.sum(area * (1025 * 3990 * h / 86400) ** 2) / area.sum()
    np.testing.assert_allclose(
        qg, (flux / np.sqrt(2)) @ (flux / np.sqrt(2)).T, atol=1e-14
    )


def test_periodogram_parseval_and_negative_cross_power():
    t = np.arange(120)
    a = np.sin(2 * np.pi * t / 12)[:, None]
    y = np.stack([a, -0.5 * a])
    f, p, _, _ = monthly_spectra(y)
    power = p.sum(1)[:, 0] * (12 / 120)
    np.testing.assert_allclose(power, [0.5, 0.125, -0.25, 0.125], atol=2e-15)
    assert f[np.argmax(p[0, :, 0])] == 1
    assert p[2, :, 0].min() < 0
    bands = band_masks(f)
    assert bands["interannual_1_to_7yr"][10]
    assert not bands["subannual"][10]


def test_slab_gain_uses_days_consistently_with_seconds_formula():
    f = np.array([0.1, 1.0, 3.0])
    h = np.array([20.0, 200.0])
    lam = np.array([0.0, 1 / (100 * 86400)])
    gain = slab_gain(f, h, lam)
    rsec = 16.072239642825945 / (1025 * 3990 * h) + lam
    osec = 2 * np.pi * f / (365.25 * 86400)
    expected = 1 / (86400 * (rsec[None] + 1j * osec[:, None]))
    np.testing.assert_allclose(gain, expected)
    assert np.all(abs(gain) <= abs(slab_gain(f, h)))


def test_short_record_long_band_is_unresolved_not_inferred_zero():
    f = np.fft.rfftfreq(60, d=1 / 12)
    assert band_masks(f)["longer_7yr_plus"].sum() == 0


def test_missing_support_and_invalid_weights_are_rejected():
    _, _, y, area, _ = fixture()
    y[0, 0, 0] = np.nan
    with pytest.raises(ValueError):
        channel_grams(y, area)
    with pytest.raises(ValueError):
        channel_grams(np.nan_to_num(y), -area)
    with pytest.raises(ValueError):
        monthly_spectra(y)
    with pytest.raises(ValueError):
        slab_gain([1.0], [-1.0])
