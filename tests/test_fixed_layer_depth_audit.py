import numpy as np

from ssta_model.analysis.fixed_layer_depth_audit import depth_comparison


def test_original_groups_and_lost_support_are_not_silently_reclassified():
    h = np.array([40.0, 100.0, 200.0, 60.0])
    a = np.array([80.0, 40.0, 200.0, np.nan])
    result = depth_comparison(h, a, np.ones(4), np.ones(4, bool))
    assert result["support_lost_original_active_cells"] == 1
    assert result["groups"]["shallow"]["area"]["relative_difference"]["mean"] == 1
    assert (
        result["groups"]["shallow"]["area"]["inverse_H_relative_change"]["mean"] == -0.5
    )
    assert result["original_to_alternative_class_transition_area_m2"] == [
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    ]


def test_volume_weights_have_volume_units_and_slab_limits():
    from ssta_model.analysis.fixed_layer_depth_audit import slab_transfer

    result = depth_comparison(
        np.array([100.0]), np.array([200.0]), np.array([3.0]), np.array([True])
    )
    metric = result["groups"]["all"]["original_volume"]["difference_m"]
    assert metric["weight_sum_m3"] == 300
    assert "area_m2" not in metric
    assert slab_transfer(100.0, 0.0) == slab_transfer(200.0, 0.0)
    assert abs(slab_transfer(200.0, 1.0)) / abs(slab_transfer(100.0, 1.0)) == 0.5
