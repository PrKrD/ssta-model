"""Conservative mapping, fallback and prescribed-source CN acceptance cases."""

import numpy as np
import pytest

from ssta_model.analysis.prescribed_subsurface import incoming_allocation, map_incoming
from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.core.preview import diffusion_stepper
from ssta_model.physics.paired_exchange import paired_exchange
from tests.test_paired_exchange import example


def test_integrated_rate_covariance_retains_signed_cancellation():
    from ssta_model.analysis.prescribed_subsurface_response import rate_covariance

    source = np.array([[1.0, 2.0], [2.0, 4.0], [3.0, 6.0]])
    sink = -0.5 * source + 3
    result = rate_covariance(source, sink, np.array([1.0, 3.0]))
    assert result["signed_covariance_K2_day2"] == pytest.approx(
        -0.5 * result["source_variance_K2_day2"]
    )
    assert result["combined_variance_K2_day2"] == pytest.approx(
        0.25 * result["source_variance_K2_day2"]
    )


def test_partial_coverage_does_not_extend_temperature_or_remove_sink():
    coarse = np.array([0, 0, 1])
    area = np.array([1.0, 1.0, 2.0])
    coarse_area = np.array([4.0, 2.0])
    up = np.array([8.0, 0.0])
    b = incoming_allocation(coarse, area, coarse_area, up)
    m, f, observed = map_incoming(
        coarse,
        b,
        np.array([3.0, np.nan, 9.0]),
        np.array([True, False, True]),
        np.array([40.0, 20.0]),
        np.ones(2, bool),
    )
    assert observed[0] == 2 and up[0] == 8
    assert m[0, 0] == 6 and f[0, 0] == 0.15
    assert m[0, 1] == 0 and f[0, 1] == 0
    assert up[0] - observed[0] == 6  # missing incoming retains explicit zero fallback


def test_signed_mapping_conserves_transport_and_heat():
    coarse = np.array([0, 1, 1])
    b = np.array([2.0, 3.0, 1.0])
    theta = np.array([[1.0, -2.0, 4.0], [-1.0, 2.0, -4.0]])
    m, f, _ = map_incoming(
        coarse, b, theta, np.ones(3, bool), np.array([20.0, 40.0]), np.ones(2, bool)
    )
    np.testing.assert_allclose(m.sum(1), theta @ b)
    np.testing.assert_allclose(
        1025 * 3990 * m.sum(1), 1025 * 3990 * np.sum(f * np.array([20.0, 40.0]), 1)
    )
    np.testing.assert_array_equal(m[0], -m[1])


def test_missing_retained_sample_rejected():
    with pytest.raises(ValueError):
        map_incoming(
            np.array([0]),
            np.array([1.0]),
            np.array([np.nan]),
            np.array([True]),
            np.array([10.0]),
            np.array([True]),
        )


def test_invalid_volume_flux_rejected():
    with pytest.raises(ValueError):
        incoming_allocation(
            np.array([0]), np.array([1.0]), np.array([1.0]), np.array([-1.0])
        )


@pytest.mark.parametrize("base", [-0.2, 0.0, 0.2])
def test_actual_cn_source_sign_energy_and_state_increment(base):
    data, g, grid = example()
    rate = np.full(grid.shape, 1 / 86400.0)
    s = diffusion_stepper(g, data, 0, 0, rate)
    s.method = "crank_nicolson"
    s.rtol = 1e-14
    old = np.zeros(grid.shape)
    flux = 1025 * 3990 * data["H"] * rate * base
    stages = []
    new, b = advance_month(
        data,
        s,
        None,
        old,
        np.zeros_like(old),
        "2008-02",
        None,
        None,
        scheme="c2",
        transport="isolated",
        max_days=0.5,
        ekman=np.zeros_like(old),
        prescribed_sources={"incoming_subsurface_heating": flux},
        stages=stages,
    )
    exact = 29 * 86400 * np.sum(data["area"] * flux)
    assert b["incoming_subsurface_heating_J"] == pytest.approx(
        exact, rel=1e-13, abs=1e-5
    )
    assert np.sign(new[0, 0]) == np.sign(base)
    assert max(x["relative_budget_residual"] for x in stages) < 1e-10
    change = 1025 * 3990 * np.sum(data["area"] * data["H"] * new)
    assert change == pytest.approx(
        b["incoming_subsurface_heating_J"] + b["obduction_damping_J"],
        rel=1e-10,
        abs=1e-5,
    )


def test_equal_incoming_and_local_anomalies_no_generalized_exchange():
    data, g, grid = example()
    rate = np.full(grid.shape, 1e-6)
    s = diffusion_stepper(g, data, 0, 0, rate)
    s.method = "crank_nicolson"
    s.rtol = 1e-14
    old = np.full(grid.shape, 0.5)
    flux = 1025 * 3990 * data["H"] * rate * old
    new, b = advance_month(
        data,
        s,
        None,
        old,
        np.zeros_like(old),
        "2009-02",
        None,
        None,
        scheme="c2",
        transport="isolated",
        max_days=0.5,
        ekman=np.zeros_like(old),
        prescribed_sources={"incoming_subsurface_heating": flux},
    )
    np.testing.assert_allclose(new, old, atol=2e-13, rtol=0)
    assert b["incoming_subsurface_heating_J"] + b[
        "obduction_damping_J"
    ] == pytest.approx(0, abs=10)


def test_zero_source_bitwise_recovers_original_operator_and_geometry():
    data, g, grid = example()
    e = paired_exchange(grid, data["area"], data["H"])
    rate = np.where(e["supported"], e["lambda"], 0)
    states = []
    snap = [x.copy() for x in [g.mass, g.area, g.mapping, grid.flux]]
    for extra in [None, {"incoming_subsurface_heating": np.zeros(grid.shape)}]:
        s = diffusion_stepper(g, data, 16, 1000, rate)
        s.method = "crank_nicolson"
        s.rtol = 1e-14
        state, b = advance_month(
            data,
            s,
            None,
            np.full(grid.shape, 0.3),
            np.ones(grid.shape),
            "2008-02",
            None,
            None,
            scheme="c2",
            max_days=0.5,
            ekman=np.zeros(grid.shape),
            prescribed_sources=extra,
            transport="isolated",
        )
        states.append(state)
    np.testing.assert_array_equal(*states)
    for before, after in zip(snap, [g.mass, g.area, g.mapping, grid.flux]):
        np.testing.assert_array_equal(before, after)
