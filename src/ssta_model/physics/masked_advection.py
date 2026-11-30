"""Packed MUSCL topology on supported subsets; no missing-ocean flux invention."""

import numpy as np

from .advection import TransportGrid


def neighbours(a, exterior=False):
    """West/east/north/south neighbours, cyclic in longitude only."""
    return (
        np.roll(a, 1, 1),
        np.roll(a, -1, 1),
        np.concatenate([np.full_like(a[:1], exterior), a[:-1]]),
        np.concatenate([a[1:], np.full_like(a[:1], exterior)]),
    )


def supported_geometry(latitude, area, depth, u, v, ocean, active, radius=6371000.0):
    """Native uniform 0.25° geometry; land impermeable, unknown ocean stays NaN.

    Core requires a supported face stencil and a supported first exterior ring.
    Thus two cardinal velocity rings exist where ocean surrounds the core.
    Land neighbours permit a zero-slope fallback, not a fictitious land tracer.
    """
    latitude = np.asarray(latitude)
    shape = depth.shape
    if shape != area.shape or shape != ocean.shape or shape != active.shape:
        raise ValueError("Geometry shapes differ")
    if shape[1] != 1440 or not np.allclose(np.diff(latitude), -0.25):
        raise ValueError("Expected complete native cyclic 0.25 degree grid")
    vector = active & np.isfinite(depth) & (depth > 0) & np.isfinite(u) & np.isfinite(v)
    tx, ty = depth * u, depth * v
    east = 0.5 * (tx + np.roll(tx, -1, 1)) * radius * np.deg2rad(0.25)
    south = np.full(shape, np.nan)
    south[:-1] = (
        -0.5
        * (ty[:-1] + ty[1:])
        * radius
        * np.cos(np.deg2rad((latitude[:-1] + latitude[1:]) / 2))[:, None]
        * np.deg2rad(0.25)
    )
    east[~ocean | ~np.roll(ocean, -1, 1)] = 0
    south[:-1][~ocean[:-1] | ~ocean[1:]] = 0
    # Do not use finite source values outside the active-temperature parent domain.
    east[~(vector & np.roll(vector, -1, 1)) & (ocean & np.roll(ocean, -1, 1))] = np.nan
    south[:-1][~(vector[:-1] & vector[1:]) & ocean[:-1] & ocean[1:]] = np.nan
    north = np.r_[np.full((1, shape[1]), np.nan), south[:-1]]
    faces = (
        vector
        & np.isfinite(east)
        & np.isfinite(np.roll(east, 1, 1))
        & np.isfinite(north)
        & np.isfinite(south)
    )
    # Keep all qualifying fragments, without a size/performance selection criterion.
    core = faces.copy()
    for neighbour in neighbours(faces | ~ocean):
        core &= neighbour
    adjacent = np.logical_or.reduce(neighbours(core))
    halo = adjacent & ~core & ocean
    second = np.logical_or.reduce(neighbours(core | halo)) & ~core & ~halo & ocean
    if not np.all(vector[halo | second]):
        raise ValueError("Unsupported exterior velocity ring")
    return {
        "vector": vector,
        "faces": faces,
        "stencil": faces,
        "core": core,
        "halo": halo,
        "second_halo": second,
        "original_physics_only": active & ~core,
        "east": east,
        "south": south,
    }


class MaskedMUSCL(TransportGrid):
    """Reuse validated MC limiter and SSP-RK2 advance on a packed face graph.

    Only rhs/topology differ from TransportGrid. The inherited advance performs
    identical CFL, stage bounds, exact interval completion and budget quadrature.
    No implicit matrix or full-grid state is built per substep.
    """

    def __init__(self, volume, core, east, south, *, kernel=None):
        self.kernel = kernel
        self.shape = core.shape
        self.active = np.flatnonzero(core)
        if not len(self.active):
            raise ValueError("No supported advection core")
        self.volume = np.asarray(volume).ravel()[self.active]
        if not np.all(np.isfinite(self.volume) & (self.volume > 0)):
            raise ValueError("Invalid active volume")
        ids = np.full(core.shape, -1, dtype=int)
        ids.ravel()[self.active] = np.arange(len(self.active))
        adjacent_ids = neighbours(ids, -1)
        self.slope_neighbours = tuple(
            np.maximum(a.ravel()[self.active], 0) for a in adjacent_ids
        )
        self.slope_x = (adjacent_ids[0].ravel()[self.active] >= 0) & (
            adjacent_ids[1].ravel()[self.active] >= 0
        )
        self.slope_y = (adjacent_ids[2].ravel()[self.active] >= 0) & (
            adjacent_ids[3].ravel()[self.active] >= 0
        )
        native = np.arange(core.size).reshape(core.shape)
        native_right = np.roll(native, -1, 1)
        lefts, rights, nsleft, nsright, fluxes, axes = [], [], [], [], [], []
        for left, right, nl, nr, f, axis in [
            (ids, np.roll(ids, -1, 1), native, native_right, east, 0),
            (ids[:-1], ids[1:], native[:-1], native[1:], south[:-1], 1),
        ]:
            use = (left >= 0) | (right >= 0)
            if not np.isfinite(f[use]).all():
                raise ValueError("Unknown face touches an advected cell")
            use &= f != 0  # Known zero land faces require no invented temperature.
            lefts.append(left[use])
            rights.append(right[use])
            nsleft.append(nl[use])
            nsright.append(nr[use])
            fluxes.append(f[use])
            axes.append(np.full(use.sum(), axis))
        self.left, self.right = np.concatenate(lefts), np.concatenate(rights)
        self.native_left, self.native_right = (
            np.concatenate(nsleft),
            np.concatenate(nsright),
        )
        self.flux, self.axis = np.concatenate(fluxes), np.concatenate(axes)
        self.has_left, self.has_right = self.left >= 0, self.right >= 0
        self.open = self.has_left != self.has_right
        self.left_safe, self.right_safe = (
            np.maximum(self.left, 0),
            np.maximum(self.right, 0),
        )
        self.donor = np.where(self.flux >= 0, self.left_safe, self.right_safe)
        self.slope_sign = np.where(self.flux >= 0, 0.5, -0.5)
        self.east_count = int(np.sum(self.axis == 0))
        self.left_edge, self.right_edge = (
            np.flatnonzero(self.has_left),
            np.flatnonzero(self.has_right),
        )
        self.left_cell, self.right_cell = (
            self.left[self.has_left],
            self.right[self.has_right],
        )
        self.left_flux, self.right_flux = (
            -self.flux[self.has_left],
            self.flux[self.has_right],
        )
        self.outward = np.where(self.has_left, self.flux, -self.flux)[self.open]
        self.open_cell = np.where(self.has_left, self.left, self.right)[self.open]
        n = len(self.active)

        def summed(values):
            return np.bincount(
                self.left[self.has_left], weights=values[self.has_left], minlength=n
            ) + np.bincount(
                self.right[self.has_right], weights=values[self.has_right], minlength=n
            )

        self.absolute_rate = summed(abs(self.flux)) / self.volume
        inward = np.bincount(
            self.left[self.has_left],
            weights=np.maximum(-self.flux[self.has_left], 0),
            minlength=n,
        ) + np.bincount(
            self.right[self.has_right],
            weights=np.maximum(self.flux[self.has_right], 0),
            minlength=n,
        )
        self.inward_rate = inward / self.volume
        self.divergence = np.bincount(
            self.left[self.has_left], weights=self.flux[self.has_left], minlength=n
        ) - np.bincount(
            self.right[self.has_right], weights=self.flux[self.has_right], minlength=n
        )

        if kernel is not None:
            self.boundary_index = np.full(len(self.flux), -1, dtype=np.int64)
            self.boundary_index[self.open] = np.arange(self.open.sum())
            self._sx = np.empty(n)
            self._sy = np.empty(n)
            self._q = np.empty(len(self.flux))

    def rhs(self, t, boundary, order=2):
        if self.kernel is None:
            return self.rhs_numpy(t, boundary, order)
        t = np.ascontiguousarray(t, dtype="f8")
        if t.shape != self.volume.shape:
            raise ValueError("Packed tracer shape differs from active volume")
        if order != 2 or not np.isfinite(t).all():
            raise ValueError("Finite MUSCL tracer required")
        (g,) = boundary
        g = np.ascontiguousarray(g, dtype="f8")
        if g.shape != self.outward.shape or not np.isfinite(g).all():
            raise ValueError("Unsupported baseline boundary state")
        rate = np.empty_like(t)
        self.kernel(
            len(t),
            len(self.flux),
            t,
            self.volume,
            self.flux,
            self.left,
            self.right,
            *self.slope_neighbours,
            self.slope_x,
            self.slope_y,
            self.axis,
            self.boundary_index,
            g,
            self._sx,
            self._sy,
            self._q,
            rate,
        )
        return rate, {
            "external_outward_K_m3_s": float(np.sum(self.outward * self._q[self.open])),
            "divergence_correction_K_m3_s": float(np.sum(t * self.divergence)),
        }

    def reconstructed_faces(self, t, boundary, order=2):
        """Instantaneous shared MUSCL traces; also available to offline diagnostics."""
        if order != 2 or not np.isfinite(t).all():
            raise ValueError("Finite MUSCL tracer required")
        west, east, north, south = self.slope_neighbours
        sx = np.where(
            self.slope_x, self.monotonized_central(t - t[west], t[east] - t), 0
        )
        sy = np.where(
            self.slope_y, self.monotonized_central(t - t[north], t[south] - t), 0
        )
        n_east = self.east_count
        slopes = np.r_[sx[self.donor[:n_east]], sy[self.donor[n_east:]]]
        q = t[self.donor] + self.slope_sign * slopes
        (g,) = boundary
        if g.shape != self.outward.shape or not np.isfinite(g).all():
            raise ValueError("Unsupported baseline boundary state")
        q[self.open] = np.where(self.outward >= 0, t[self.open_cell], g)
        return q

    def rhs_numpy(self, t, boundary, order=2):
        q = self.reconstructed_faces(t, boundary, order)
        n = len(t)
        rate = np.bincount(
            self.left_cell,
            weights=self.left_flux * (q[self.left_edge] - t[self.left_cell]),
            minlength=n,
        )
        rate += np.bincount(
            self.right_cell,
            weights=self.right_flux * (q[self.right_edge] - t[self.right_cell]),
            minlength=n,
        )
        return rate / self.volume, {
            "external_outward_K_m3_s": float(np.sum(self.outward * q[self.open])),
            "divergence_correction_K_m3_s": float(np.sum(t * self.divergence)),
        }

    def step(self, field, duration, boundary, cfl=0.25):
        result, diagnostics = self.advance(
            np.asarray(field).ravel()[self.active], duration, boundary, "muscl", cfl=cfl
        )
        new = field.copy()
        new.ravel()[self.active] = result
        return new, diagnostics
