import numpy as np

from ssta_model.analysis.oleander_eligibility import depth_metrics, edges, locate


def test_cell_mapping_uses_half_open_boundaries_not_nearest_extrapolation():
    bounds = edges(np.array([0.25, 0.75, 1.25]))
    np.testing.assert_array_equal(
        locate(np.array([-0.01, 0.49, 0.5, 1.50]), bounds), [-1, 0, 1, 3]
    )


def test_depth_coverage_excludes_missing_internal_bins_and_surface():
    depth = np.array([20, 40, 60, 80, 100, np.nan])
    good = np.array([True, True, False, True, True, False])
    row = depth_metrics(depth, good, 90, 1.5, 50)
    assert row["brackets_H"]
    assert row["paired_internal_missing_bins"] == 1
    assert row["sampled_fraction_H"] == 30 / 90
    assert not row["reaches_H_plus_50"]
    assert not row["continuous_sampled_span"]
