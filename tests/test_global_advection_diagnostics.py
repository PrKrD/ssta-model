"""Area weighting and artificial-boundary rings independent of local datasets."""

import numpy as np
import pytest

from ssta_model.analysis.global_advection_diagnostics import (
    interior_masks,
    metric,
    reduce_months,
)


def test_area_weighted_skill_and_missing_observations():
    a = np.array([1.0, 3.0, 99.0])
    b = np.array([0.0, 1.0, np.nan])
    d = metric(a, b, np.array([3.0, 1.0, 100.0]))
    assert d["matched_cells"] == 2
    assert d["RMSE"] == pytest.approx(np.sqrt(7 / 4))
    assert d["bias"] == pytest.approx(1.25)
    assert d["spatial_r"] == pytest.approx(1.0)
    assert d["variance"] == pytest.approx(0.75)
    assert reduce_months([d, d])["RMSE"] == pytest.approx(d["RMSE"])


def test_boundary_buffer_is_periodic_and_does_not_erode_coast():
    ocean = np.ones((16, 24), bool)
    ocean[7, 12] = False
    core = ocean.copy()
    core[:2] = False
    core[-2:] = False
    interior, distance = interior_masks(core, ocean)
    assert distance[2, 0] == 0
    assert distance[6, 0] >= 4
    assert interior[7, 11]  # Next to physical land, far from the artificial edge.
    assert interior[7, 0] and interior[7, -1]  # Longitude has no artificial edge.
    assert not interior[2].any()
    assert not interior[7, 12]
