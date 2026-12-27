"""Controlled conservation, topology and accelerated-equivalence checks."""

import shutil

import numpy as np
import pytest

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.preview import (
    aggregate,
    block_layout,
    cache_identity,
    preview_inputs,
    projected_diffusion,
)
from ssta_model.physics.masked_advection import MaskedMUSCL


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable; NumPy remains supported")
    return load_kernel(tmp_path_factory.mktemp("muscl"))[0]


@pytest.mark.parametrize("closed", [False, True])
def test_c_native_equivalence_and_constant(kernel, closed):
    rng = np.random.default_rng(92)
    shape = (10, 16)
    core = np.ones(shape, bool)
    if not closed:
        core[:2] = core[-2:] = False
        core[4, 6] = False
    volume = rng.uniform(100, 200, shape)
    east = rng.uniform(-0.1, 0.1, shape)
    south = rng.uniform(-0.1, 0.1, shape)
    if closed:
        south[:] = 0
    original = MaskedMUSCL.idealized(volume, core, east, south)
    accelerated = MaskedMUSCL.idealized(volume, core, east, south, kernel=kernel)
    field = rng.normal(size=shape)

    def boundary(seconds):
        return (np.full(original.open.sum(), 0.3 + seconds * 1e-5),)

    a, di = original.step(field, 2000, boundary)
    b, dj = accelerated.step(field, 2000, boundary)
    np.testing.assert_allclose(a, b, rtol=0, atol=3e-14)
    assert di["substeps"] == dj["substeps"]
    assert di["relative_budget_residual"] < 2e-12
    assert dj["relative_budget_residual"] < 2e-12
    constant, _ = accelerated.step(
        np.full(shape, 2.0), 2000, lambda s: (np.full(original.open.sum(), 2.0),)
    )
    np.testing.assert_array_equal(constant, 2.0)
    with pytest.raises(ValueError, match="Packed tracer shape"):
        accelerated.rhs(np.ones(len(accelerated.active) + 1), boundary(0))
    with pytest.raises(ValueError, match="Unsupported baseline"):
        accelerated.rhs(field.ravel()[accelerated.active], (np.array([np.nan]),))


def source():
    shape = (8, 16)
    y, x = np.indices(shape)
    active = np.ones(shape, bool)
    active[2, 3] = False
    h = np.where(active, 20.0 + y + x, np.nan)
    return dict(
        latitude=50 - np.arange(8) * 0.25,
        longitude=np.arange(16) * 0.25,
        H=h,
        area=np.full(shape, 1e8),
        active=active,
        ocean=active,
        initial=np.where(active, x / 10, np.nan),
        following=np.where(active, x / 10 + 0.2, np.nan),
        beta=np.ones((12, *shape)),
        pc=np.ones(12),
        core=active.copy(),
        east=np.ones(shape),
        south=np.zeros(shape),
    )


def test_coarse_volume_heat_forcing_and_missing_transport():
    fine = source()
    fine["east"][3, 7] = np.nan
    coarse = preview_inputs(fine, 2)
    np.testing.assert_allclose(
        np.nansum(coarse["area"] * coarse["H"]),
        np.nansum(fine["area"] * fine["H"]),
        rtol=2e-15,
    )
    np.testing.assert_allclose(
        np.nansum(coarse["area"] * coarse["H"] * coarse["initial"]),
        np.nansum(fine["area"] * fine["H"] * fine["initial"]),
        rtol=2e-15,
    )
    assert np.isnan(coarse["east"][1, 3])
    assert not coarse["core"][1, 3]
    assert coarse["east"][0, -1] == 2  # Includes original cyclic seam face.
    assert np.all(coarse["forcing"][coarse["active"]] == 12)
    assert coarse["active_fraction"][1, 1] == 0.75
    assert np.all(np.diff(coarse["latitude"]) < 0)
    assert np.all(np.diff(coarse["longitude"]) > 0)


def test_projected_diffusion_symmetric_conservative_constant():
    fine = source()
    coarse = preview_inputs(fine, 2)
    geometry = projected_diffusion(fine, coarse, 1000.0)
    np.testing.assert_allclose(
        geometry.matrix.toarray(), geometry.matrix.T.toarray(), atol=0
    )
    np.testing.assert_allclose(
        geometry.exchange(np.ones(len(geometry.mass))), 0, atol=0
    )
    assert abs(geometry.exchange(np.arange(len(geometry.mass))).sum()) < 1e-7
    assert np.all(geometry.mass > 0)
    x = np.arange(len(geometry.mass), dtype=float)
    assert x @ (geometry.matrix @ x) > 0


def test_polar_row_and_empty_aggregation():
    mapping, latitude, longitude, _ = block_layout(
        np.array([90.0, 89.75, 89.5, 89.25, 89.0]), np.arange(8) * 0.25, 2
    )
    assert latitude[0] == 90 and mapping[0, -1] == 3
    assert len(latitude) == 3 and len(longitude) == 4
    result = aggregate(
        np.ones((5, 8)), np.ones((5, 8)), mapping, (3, 4), np.zeros((5, 8), bool)
    )
    assert np.isnan(result).all()


@pytest.mark.parametrize(
    "key",
    [
        "gamma",
        "kappa",
        "advection",
        "resolution",
        "data_version",
        "code_version",
        "period",
    ],
)
def test_cache_parameter_isolation(key):
    settings = dict(
        gamma=16.0,
        kappa=1000.0,
        advection=True,
        resolution=0.25,
        data_version="a",
        code_version="b",
        period="1979-1980",
    )
    original = cache_identity(settings)
    assert original == cache_identity(dict(reversed(list(settings.items()))))
    settings[key] = "changed"
    assert original != cache_identity(settings)
