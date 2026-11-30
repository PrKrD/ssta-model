"""Empirical weighting of tracer tendencies, never of physical volume geometry."""

import numpy as np

from ssta_model.physics.advection import TransportGrid


class WeightedAdvection(TransportGrid):
    """Use unchanged MUSCL stages/CFL, scaling every RHS and tracer ledger.

    Physical face fluxes, divergence, volumes and CFL rates remain those of grid.
    Only the temperature tendency and its actual stage-weighted tracer energies
    are multiplied. This does not preserve the full paired single-tracer closure.
    """

    def __init__(self, grid, weight):
        if not np.isfinite(weight) or not 0 <= weight <= 1:
            raise ValueError("Advection tendency weight must be between zero and one")
        self.grid = grid
        self.tendency_weight = float(weight)

    def __getattr__(self, name):
        return getattr(self.grid, name)

    def rhs(self, state, boundary, order=2):
        rate, ledger = self.grid.rhs(state, boundary, order)
        return self.tendency_weight * rate, {
            name: self.tendency_weight * value for name, value in ledger.items()
        }

    def step(self, field, duration, boundary, cfl=0.25):
        result, diagnostics = self.advance(
            np.asarray(field).ravel()[self.active], duration, boundary, "muscl", cfl=cfl
        )
        updated = field.copy()
        updated.ravel()[self.active] = result
        return updated, diagnostics
