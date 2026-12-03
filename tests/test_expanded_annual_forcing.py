import numpy as np
import pytest

from ssta_model.expanded_annual_forcing import AnnualForcing
from ssta_model.forcing.historical import reconstruct_month


@pytest.mark.parametrize("modes", [12, 24])
def test_external_pc_sources_match_direct_contraction_and_zero(modes):
    rng = np.random.default_rng(302)
    beta = rng.normal(size=(modes, 4, 7))
    pc = rng.normal(size=modes) + 2
    forcing = AnnualForcing(pc[None], beta, -2 * beta, {"test": True})
    expected = sum(beta[k] * pc[k] for k in range(modes))
    np.testing.assert_allclose(forcing.sources(pc)[0], expected, rtol=2e-14, atol=2e-14)
    np.testing.assert_allclose(forcing(0)[0], expected, rtol=2e-14, atol=2e-14)
    np.testing.assert_array_equal(forcing.sources(np.zeros(modes))[0], 0)
    np.testing.assert_array_equal(forcing.sources(np.zeros(modes))[1], 0)
    np.testing.assert_allclose(forcing.sources(pc)[1], -2 * expected)


def test_mode_validation_does_not_allow_broadcast_or_recenter():
    b = np.ones((24, 2, 3))
    np.testing.assert_array_equal(reconstruct_month(np.ones(24) * 3, b), 72)
    for pc in [np.ones(12), np.ones((24, 1)), np.ones(24) * np.nan, np.zeros(0)]:
        with pytest.raises(ValueError):
            reconstruct_month(pc, b)


def test_native_absolute_scale_handles_observed_spatial_cancellation():
    from ssta_model.fixed_layer_baseline import checked_quadrature

    # Recorded South October1980 stopped fragment: direct kernel quadrature is
    # exact, but signed temperatures cancel inside each spatial up/down sum.
    up, down = 1231784312.7236454, 449472548.82717556
    signed = 782311763.8964975
    native_absolute = 2782820275794.4497
    samples = [[up, down, 0.0, 0.0]] * 2
    with pytest.raises(RuntimeError):
        checked_quadrature(samples, [signed, signed], 1.0, signed, 66380)
    _, record = checked_quadrature(
        samples,
        [signed, signed],
        1.0,
        signed,
        66380,
        [native_absolute, native_absolute],
    )
    assert record["direct_signed_error_K_m3"] == 0
    assert (
        abs(record["gross_minus_signed_K_m3"]) > record["original_net_gross_bound_K_m3"]
    )
    assert abs(record["gross_minus_signed_K_m3"]) < record["floating_point_bound_K_m3"]
    with pytest.raises(AssertionError):
        checked_quadrature(
            samples,
            [signed, signed],
            1.0,
            signed + 1.0,
            66380,
            [native_absolute, native_absolute],
        )
