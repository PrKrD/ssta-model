"""Minimal BE/ABA orchestration with unchanged physical kernels and ledgers."""

import numpy as np
import pytest

from ssta_model.core.higher_order_coupling import SCHEMES, advance_month
from ssta_model.core.preview import diffusion_stepper
from ssta_model.physics.paired_exchange import paired_exchange
from tests.test_paired_exchange import example


def test_be_aba_uses_actual_endpoint_energy_and_aba_order():
    data, g, grid = example()
    exchange = paired_exchange(grid, data["area"], data["H"])
    rate = np.where(exchange["supported"], exchange["lambda"], 0.0)
    s = diffusion_stepper(g, data, 16, 1000, rate)
    s.method = SCHEMES["a2"][0]
    s.rtol = 1e-14
    old = np.broadcast_to(np.linspace(-0.2, 0.2, grid.shape[1]), grid.shape).copy()
    stages = []
    state, b = advance_month(
        data,
        s,
        grid,
        old,
        np.full(grid.shape, 10.0),
        "1979-02",
        old,
        old,
        scheme="a2",
        max_days=7,
        ekman=np.full(grid.shape, 5.0),
        stages=stages,
    )
    assert [r["operator"] for r in stages[:3]] == ["A", "B", "A"]
    assert all(
        r["temperature_quadrature"] == "endpoint"
        for r in stages
        if r["operator"] == "B"
    )
    assert b["coupling_pieces"] == 4 and b["whole_step_relative_budget"] < 1e-8
    assert b["atmospheric_forcing_J"] == pytest.approx(
        28 * 86400 * 10 * np.sum(data["area"])
    )
    assert b["ekman_mean_gradient_J"] == pytest.approx(
        28 * 86400 * 5 * np.sum(data["area"])
    )
    assert np.isfinite(state).all()


def test_be_aba_is_first_order_under_scalar_affine_relaxation():
    from ssta_model.core.diffusion import DiffusionStepper
    from tests.test_horizontal_diffusion import setup

    g, _, area, h, valid = setup(kappa=0)
    rate = 1 / (28 * 86400.0)
    gamma = rate * 1025 * 3990 * 50
    errors = []
    for n in [28, 56]:
        s = DiffusionStepper(
            g, h, area, 1025, 3990, gamma, method="backward_euler", rtol=1e-14
        )
        initial = np.zeros(valid.shape)
        actual, b = advance_month(
            {"area": area, "H": h, "active": valid},
            s,
            None,
            initial,
            np.full(valid.shape, 0.3 * gamma),
            "1979-02",
            initial,
            initial,
            scheme="a2",
            max_days=28 / n,
            ekman=initial,
        )
        expected = 0.3 * (1 - (1 + 1 / n) ** (-n))
        np.testing.assert_allclose(actual, expected, atol=1e-13, rtol=1e-12)
        assert b["whole_step_relative_budget"] < 1e-8
        errors.append(abs(actual[0, 0] - 0.3 * (1 - np.exp(-1))))
    assert 0.9 < np.log2(errors[0] / errors[1]) < 1.1
