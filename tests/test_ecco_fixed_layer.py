import numpy as np

from ssta_model.analysis.ecco_fixed_layer import (
    layer_weights,
    quadrature,
    region_faces,
    weighted_column,
)


def test_rotated_seam_has_one_shared_flux_with_opposite_cell_sign():
    u = np.zeros((1, 13, 90, 90))
    v = np.zeros_like(u)
    u[0, 2, 72, 0] = 9
    f = region_faces(u, v, np.array([10, 2]), np.array([89, 72]), np.array([17, 0]))
    np.testing.assert_array_equal(f[3], [[9, 0]])
    np.testing.assert_array_equal(f[0], [[0, 9]])
    np.testing.assert_array_equal(f[0] - f[3], [[-9, 9]])


def test_fixed_cut_and_dry_fill():
    w = layer_weights(np.array([0, 10, 20, 30]), np.array([15]))
    np.testing.assert_array_equal(w[:, 0], [1, 0.5, 0])
    np.testing.assert_array_equal(
        weighted_column(np.array([[2], [4], [np.nan]]), w), [4]
    )


def test_quadrature_weights_cover_constant_field():
    _, w = quadrature(np.array([[0, 48], [1, 48], [1, 49], [0, 49]]), 8)
    np.testing.assert_allclose(w.sum(), 1)
    assert np.all(w > 0)
