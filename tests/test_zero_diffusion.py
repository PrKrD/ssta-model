import numpy as np

from ssta_model.analysis import zero_diffusion_response as response
from ssta_model.fixed_layer_baseline import CellProbe, implicit_increments
from ssta_model.zero_diffusion_experiment import QuadraticProbe, zero_stepper
from tests.test_horizontal_diffusion import setup
from tests.test_paired_exchange import example


def test_zero_diffusion_keeps_polar_geometry_and_projection():
    h = np.arange(12, dtype=float).reshape(3, 4) + 30
    g, _, area, h, active = setup(lat=(90, 89.75, 89.5), depth=h, kappa=1)
    item = {
        "geometry": g,
        "data": {"area": area, "H": h},
        "exchange": {"supported": active, "lambda": np.zeros_like(h)},
    }
    parameters = {"gamma_w_m2_k": 16.072239642825945, "kappa_m2_s": 1000.0}
    before = g.conductance.copy()
    s = zero_stepper(item, parameters, None, control=True)
    old = np.arange(12, dtype=float).reshape(3, 4) / 10
    new, _ = s.step(old, np.zeros_like(old), 43200)
    assert np.ptp(new[0]) == 0
    fields, projection = implicit_increments(
        s, old, new, np.zeros_like(old), np.zeros_like(old), 43200
    )
    np.testing.assert_array_equal(fields["horizontal_diffusion"], projection)
    assert np.max(abs(projection[0])) > 0
    np.testing.assert_array_equal(g.conductance, before)
    assert parameters["kappa_m2_s"] == 1000
    np.testing.assert_allclose(new - old, sum(fields.values()), atol=3e-15)


def test_readonly_advection_quadratic_probe_preserves_states_and_closes():
    data, _, grid = example()
    core = np.zeros(grid.shape, bool)
    core.ravel()[grid.active] = True
    east = np.full(grid.shape, 100.0)
    east[2, 5] *= 2
    args = (data["area"] * data["H"], core, east, np.zeros(grid.shape))
    plain, probe = CellProbe.idealized(*args), QuadraticProbe.idealized(*args)
    old = np.broadcast_to(np.linspace(-0.3, 0.4, grid.shape[1]), grid.shape).copy()

    def boundary(t):
        return (np.full(grid.open.sum(), 0.1),)

    a, info = plain.step(old, 1000, boundary)
    b, other = probe.step(old, 1000, boundary)
    np.testing.assert_array_equal(a, b)
    assert info == other
    r = probe.q_records[0]
    np.testing.assert_allclose(
        r["change"],
        sum(
            r[k]
            for k in [
                "external_quadratic_flux",
                "divergence",
                "inflow_mixing_defect",
                "internal_spatial_flux_defect",
                "RK_quadrature_defect",
            ]
        ),
        atol=1e-7,
        rtol=1e-12,
    )
    assert r["inflow_mixing_defect"] <= 0


def test_cardinal_pairs_respect_inactive_cells_and_hemisphere_boundaries():
    active = np.ones(12, bool)
    active[1] = False
    pairs = response.adjacent_pairs([(2, 3), (2, 3)], active)
    assert np.all(active[pairs])
    assert np.all((pairs[:, 0] < 6) == (pairs[:, 1] < 6))
    assert np.all(pairs[:, 0] != pairs[:, 1])
    assert [2, 0] in pairs.tolist()


def test_neighbour_diagnostics_distinguish_static_contrast_from_fluctuations():
    value = np.array([[0.0, 1.0, 2.0], [1.0, 2.0, 3.0], [2.0, 3.0, 4.0]])
    pairs = np.array([[0, 1], [1, 2]])
    result = response.pair_diagnostics(value, np.ones(3), pairs)
    assert result["raw_RMS_K"] == 1
    assert result["centred_RMS_K"] == 0
    assert result["mean_temporal_correlation"] == 1
    one = response.pair_diagnostics(value[:1], np.ones(3), pairs)
    assert np.isnan(one["mean_temporal_correlation"])
    assert one["raw_RMS_K"] == 1


def test_fixed_checker_stencil_detects_local_alternation():
    row, col = np.indices((2, 4))
    checker = (-1.0) ** (row + col)
    values = np.arange(1.0, 4.0)[:, None] * checker.ravel()[None]
    geom = {
        "active": np.ones(8, bool),
        "area": np.ones(8),
        "lat": np.repeat([40.0, 39.0], 4),
        "lon": np.tile([0.0, 90.0, 180.0, 270.0], 2),
    }
    result = response.grid_diagnostics(values, geom, [(2, 4)])
    np.testing.assert_allclose(result["checker_2x2_RMS_K"], [1, 2, 3])
    np.testing.assert_allclose(result["checker_2x2_maximum_K"], [1, 2, 3])


def test_internal_flux_defect_matches_upwind_jump_energy_for_step_profile():
    from ssta_model.zero_diffusion_experiment import QuadraticProbe
    from tests.test_paired_exchange import example

    data, _, grid = example()
    core = np.zeros(grid.shape, bool)
    core.ravel()[grid.active] = True
    east = np.full(grid.shape, 100.0)
    east[2, 5] *= 2
    probe = QuadraticProbe.idealized(
        data["area"] * data["H"], core, east, np.zeros(grid.shape)
    )
    old = np.zeros(grid.shape)
    old[2:4, 5:7] = 1.0

    def boundary(t):
        return (np.zeros(grid.open.sum()),)

    probe.step(old, 1000.0, boundary)
    packed = old.ravel()[probe.active]
    inside = ~probe.open
    expected = -0.5 * np.sum(
        abs(probe.flux[inside])
        * (packed[probe.left[inside]] - packed[probe.right[inside]]) ** 2
    )
    assert expected < 0
    np.testing.assert_allclose(probe.q_samples[0][-1], expected, rtol=1e-12)
