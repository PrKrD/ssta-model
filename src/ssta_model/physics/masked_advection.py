"""Packed MUSCL topology on supported subsets; no missing-ocean flux invention."""

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .advection import TransportGrid, masked_step, require_state

OPERATOR = "masked-muscl-mc/wet-pairs-v2"
LEGACY = "masked-muscl-mc/core-only-v1"
_LEGACY = object()


def _digest(a):
    a = np.ascontiguousarray(a)
    h = hashlib.sha256(str((a.shape, a.dtype.str)).encode())
    h.update(a.view(np.uint8))
    return h.hexdigest()


@dataclass(frozen=True, init=False, eq=False)
class WetFaces:
    """Static physical connectivity. East wraps; the final south edge is absent."""

    east: np.ndarray
    south: np.ndarray
    ocean_sha256: str
    mapping_sha256: str

    def __init__(self, ocean, mapping=None):
        wet = np.asarray(ocean)
        if (
            wet.ndim != 2
            or not wet.size
            or np.ma.is_masked(ocean)
            or not np.isin(wet, [0, 1]).all()
        ):
            raise ValueError("Missing or unknown native ocean connectivity")
        wet = wet.astype(bool, copy=False)
        if mapping is None:
            mapping = np.arange(wet.size).reshape(wet.shape)
        m = np.asarray(mapping)
        if m.shape != wet.shape or m.dtype.kind not in "iu" or np.ma.is_masked(mapping):
            raise ValueError("Invalid native block mapping")
        m = m.astype(np.int64, copy=False)
        nx = int(m[0, -1]) + 1
        if nx < 1 or nx > wet.shape[1]:
            raise ValueError("Invalid longitude block count")
        y, x = m[:, 0] // nx, m[0]
        if (
            x[0] != 0
            or y[0] != 0
            or not np.isin(np.diff(x), [0, 1]).all()
            or not np.isin(np.diff(y), [0, 1]).all()
            or not np.array_equal(m, y[:, None] * nx + x)
        ):
            raise ValueError("Expected ordered rectangular native block mapping")
        # Inspect actual boundary children, not velocities or block wet fractions.
        last_x = np.r_[np.flatnonzero(np.diff(x)), len(x) - 1]
        last_y = np.r_[np.flatnonzero(np.diff(y)), len(y) - 1]
        east = wet[:, last_x] & wet[:, (last_x + 1) % wet.shape[1]]
        south = np.zeros((len(last_y), wet.shape[1]), bool)
        south[:-1] = wet[last_y[:-1]] & wet[last_y[:-1] + 1]
        for name, a, axis, last in [
            ("east", east, 0, last_y),
            ("south", south, 1, last_x),
        ]:
            mask = np.logical_or.reduceat(a, np.r_[0, last[:-1] + 1], axis=axis)
            object.__setattr__(
                self, name, np.frombuffer(mask.tobytes(), bool).reshape(mask.shape)
            )
        object.__setattr__(self, "ocean_sha256", _digest(wet))
        object.__setattr__(self, "mapping_sha256", _digest(m))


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

    @classmethod
    def idealized(cls, volume, core, east, south, *, kernel=None):
        """Explicit synthetic contract: fully wet rectangular parent."""
        return cls(
            volume,
            core,
            east,
            south,
            connectivity=WetFaces(np.ones(core.shape, bool)),
            kernel=kernel,
        )

    @classmethod
    def legacy(cls, *args, **kwargs):
        """Historical characterization only; no prospective production default."""
        return cls(*args, connectivity=_LEGACY, **kwargs)

    def __init__(self, volume, core, east, south, *, connectivity, kernel=None):
        if (
            core.ndim != 2
            or core.dtype != bool
            or any(np.shape(a) != core.shape for a in (volume, east, south))
        ):
            raise ValueError("Expected aligned volume, boolean core and face grids")
        self.kernel = kernel
        self.connectivity = connectivity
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
        if isinstance(connectivity, WetFaces):
            if connectivity.east.shape != core.shape:
                raise ValueError("Connectivity and computational geometry differ")
            for axis, mask, wet, flux in [
                (1, self.slope_x, connectivity.east, east),
                (0, self.slope_y, connectivity.south, south),
            ]:
                touch = core | np.roll(core, -1, axis)
                if axis == 0:
                    touch[-1] = False
                if np.any(touch & ~wet & (flux != 0)):
                    raise ValueError("Transport across disconnected native interface")
                mask &= (wet & np.roll(wet, 1, axis)).ravel()[self.active]
                mask.flags.writeable = False
        elif connectivity is not _LEGACY:
            raise ValueError("Explicit wet connectivity required")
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
            # Only packed cell and opening indices cross the narrow ABI.
            # Counts, grid offsets and ledger arithmetic remain wide.
            if max(n, len(self.flux)) > np.iinfo(np.int32).max:
                raise ValueError("Packed grid exceeds int32; use the NumPy backend")
            self.left = self.left.astype(np.int32)
            self.right = self.right.astype(np.int32)
            self.slope_neighbours = tuple(
                v.astype(np.int32) for v in self.slope_neighbours
            )
            self._open_edges = np.flatnonzero(self.open)
            self._bins = None
            self.boundary_index = np.full(len(self.flux), -1, dtype=np.int32)
            self.boundary_index[self.open] = np.arange(self.open.sum())
            self._sx = np.empty(n)
            self._sy = np.empty(n)
            self._q = np.empty(len(self.flux))

        self.graph_identity = self.transport_identity()
        self._source_faces = (_digest(east), _digest(south))

    def verify_transport(self, data):
        if self.transport_identity() != self.graph_identity:
            raise ValueError("Changed packed transport graph")
        if "east" in data or "south" in data:
            if (
                "east" not in data
                or "south" not in data
                or self._source_faces != (_digest(data["east"]), _digest(data["south"]))
            ):
                raise ValueError("Different declared transport faces")
        if "connectivity" in data and self.connectivity is not _LEGACY:
            c = data["connectivity"]
            if (c.ocean_sha256, c.mapping_sha256) != self.graph_identity[1]:
                raise ValueError("Different declared wet connectivity")

    def transport_identity(self):
        """Bind packed ordering, donors, incidence, stencils and transport at admission."""
        keys = (
            "active",
            "volume",
            "native_left",
            "native_right",
            "left",
            "right",
            "has_left",
            "has_right",
            "left_cell",
            "right_cell",
            "left_flux",
            "right_flux",
            "left_edge",
            "right_edge",
            "slope_sign",
            "east_count",
            "open",
            "open_cell",
            "outward",
            "donor",
            "flux",
            "axis",
            "slope_x",
            "slope_y",
            "absolute_rate",
            "inward_rate",
            "divergence",
        )
        arrays = [getattr(self, k) for k in keys]
        arrays.extend(self.slope_neighbours)
        if self.kernel is not None:
            arrays.extend((self.boundary_index, self._open_edges))
        c = self.connectivity
        topology = LEGACY if c is _LEGACY else (c.ocean_sha256, c.mapping_sha256)
        return self.shape, topology, tuple(_digest(a) for a in arrays)

    def operator_identity(self):
        """Separate reconstruction identity from unchanged physical geometry."""
        c = self.connectivity
        return {
            "scheme": LEGACY if c is _LEGACY else OPERATOR,
            "connectivity": None
            if c is _LEGACY
            else dict(
                ocean=c.ocean_sha256,
                mapping=c.mapping_sha256,
                east=_digest(c.east),
                south=_digest(c.south),
            ),
            "packed": {
                k: _digest(getattr(self, k))
                for k in (
                    "active",
                    "volume",
                    "native_left",
                    "native_right",
                    "flux",
                    "axis",
                    "slope_x",
                    "slope_y",
                )
            },
            "sources": {
                p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in (Path(__file__), Path(__file__).with_name("advection.py"))
            },
            "backend": "numpy" if self.kernel is None else self.kernel.implementation,
            "numpy": np.__version__,
        }

    def require_compatible(self, execution):
        if execution.get("masked_advection") != self.operator_identity():
            raise ValueError(
                "Missing or incompatible masked advection restart identity"
            )

    def rhs(self, t, boundary, order=2):
        if np.shape(t) != self.volume.shape:
            raise ValueError("Packed tracer shape differs from active volume")
        require_state(t, self.volume.shape)
        if self.kernel is None:
            return self.rhs_numpy(t, boundary, order)
        t = np.ascontiguousarray(t, dtype="f8")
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
            bins=self._bins,
            east_count=self.east_count,
        )
        return rate, {
            "external_outward_K_m3_s": float(
                np.sum(self.outward * self._q[self._open_edges])
            ),
            "divergence_correction_K_m3_s": float(np.sum(t * self.divergence)),
        }

    def reconstructed_faces(self, t, boundary, order=2):
        """Instantaneous shared MUSCL traces; also available to offline diagnostics."""
        require_state(t, self.volume.shape)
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
        return self._rhs_from_faces(t, self.reconstructed_faces(t, boundary, order))

    def _rhs_from_faces(self, t, q):
        """Apply the NumPy tendency to the current stage's reconstructed faces."""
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
        return masked_step(self, field, duration, boundary, cfl)
