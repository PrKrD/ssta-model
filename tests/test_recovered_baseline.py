"""Recovery diagnostic checks retain physical guards and raw roundoff evidence."""

import pytest


def test_signed_quadrature_retains_gross_cancellation_roundoff():
    from ssta_model.fixed_layer_baseline import checked_quadrature

    # A representable small net beside separately rounded large signed sums.
    samples = [[1e16, 1e16 - 2.0, 0.0, 0.0], [1e16, 1e16 - 2.0, 0.0, 0.0]]
    q, record = checked_quadrature(samples, [1.0, 1.0], 1.0, 1.0, 100000)
    assert record["direct_signed_error_K_m3"] == 0.0
    assert q["up_A_K_m3"] - q["down_A_K_m3"] == 2.0
    assert record["gross_minus_signed_K_m3"] == 1.0
    assert abs(record["gross_minus_signed_K_m3"]) < record["floating_point_bound_K_m3"]
    with pytest.raises(AssertionError):
        checked_quadrature(samples, [1.0, 1.0], 1.0, 2.0, 100000)
