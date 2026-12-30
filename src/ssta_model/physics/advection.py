"""Experimental fixed-volume temperature advection, independent of SST orchestration.

Volume transports are m³/s; V=HA is m³; tendencies are K/s. The explicit
transport-divergence correction preserves constant temperature in divergent flow.
No subduction, exchange or obduction coefficient is used.
"""

from dataclasses import dataclass, field
from time import perf_counter

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu


def require_state(field, shape):
    """Scientific states are oriented float64 arrays; never coerce or alias."""
    if (
        not isinstance(field, np.ndarray)
        or field.shape != shape
        or field.dtype != np.float64
        or np.ma.isMaskedArray(field)
    ):
        raise ValueError(f"Expected float64 temperature state of shape {shape}")


def masked_step(grid, field, duration, boundary, cfl):
    require_state(field, grid.shape)
    packed = field.ravel()[grid.active]
    result, diagnostics = grid.advance(packed, duration, boundary, "muscl", cfl=cfl)
    new = np.array(field, copy=True, order="C")
    new.ravel()[grid.active] = result
    return new, diagnostics


@dataclass
class TransportGrid:
    volume: np.ndarray
    east: np.ndarray
    south: np.ndarray
    periodic_x: bool = False
    factors: dict = field(default_factory=dict, init=False)

    def __post_init__(self):
        self.volume = np.asarray(self.volume, dtype=float)
        self.east = np.asarray(self.east, dtype=float)
        self.south = np.asarray(self.south, dtype=float)
        ny, nx = self.volume.shape
        if self.east.shape != (ny, nx + 1) or self.south.shape != (ny + 1, nx):
            raise ValueError("Face flux shapes differ from cell volumes")
        if not (
            np.isfinite(self.volume).all()
            and (self.volume > 0).all()
            and np.isfinite(self.east).all()
            and np.isfinite(self.south).all()
        ):
            raise ValueError("All volumes and face fluxes must have support")
        if self.periodic_x and not np.array_equal(self.east[:, 0], self.east[:, -1]):
            raise ValueError("Periodic seam must have one identical transport")
        self.divergence = (
            self.east[:, 1:] - self.east[:, :-1] + self.south[1:] - self.south[:-1]
        )
        inward = (
            np.maximum(self.east[:, :-1], 0)
            + np.maximum(-self.east[:, 1:], 0)
            + np.maximum(self.south[:-1], 0)
            + np.maximum(-self.south[1:], 0)
        )
        absolute = (
            abs(self.east[:, :-1])
            + abs(self.east[:, 1:])
            + abs(self.south[:-1])
            + abs(self.south[1:])
        )
        self.inward_rate = inward / self.volume
        self.absolute_rate = absolute / self.volume
        self.matrix = self._matrix()
        self.setup_seconds = 0.0
        self.max_linear_residual = 0.0

    def _matrix(self):
        """The same donor-cell spatial operator as rhs(order=1), generally nonsymmetric."""
        ny, nx = self.volume.shape
        ids = np.arange(ny * nx).reshape(ny, nx)
        rows = [ids.ravel()]
        cols = [ids.ravel()]
        values = [-self.inward_rate.ravel()]
        for flux, axis, shift in [
            (self.east[:, :-1], 1, 1),
            (-self.east[:, 1:], 1, -1),
            (self.south[:-1], 0, 1),
            (-self.south[1:], 0, -1),
        ]:
            use = flux > 0
            if axis == 0:
                use[0 if shift == 1 else -1] = False
            elif not self.periodic_x:
                use[:, 0 if shift == 1 else -1] = False
            rows.append(ids[use])
            cols.append(np.roll(ids, shift, axis=axis)[use])
            values.append((flux / self.volume)[use])
        return coo_matrix(
            (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
            shape=(ny * nx, ny * nx),
        ).tocsr()

    @staticmethod
    def monotonized_central(a, b):
        """MC piecewise-linear slope; face states stay in adjacent-cell bounds."""
        magnitude = np.minimum(np.minimum(2 * abs(a), 2 * abs(b)), 0.5 * abs(a + b))
        return np.where(a * b > 0, np.sign(a) * magnitude, 0.0)

    def face_states(self, t, boundary, order):
        require_state(t, self.volume.shape)
        if not np.isfinite(t).all():
            raise ValueError("Invalid tracer")
        west, east, north, south = boundary
        ny, nx = t.shape
        if not (
            all(np.isfinite(a).all() for a in boundary)
            and west.shape == east.shape == (ny,)
            and north.shape == south.shape == (nx,)
        ):
            raise ValueError("Unsupported boundary tracer values")
        sx = np.zeros_like(t)
        sy = np.zeros_like(t)
        if order == 2:
            sx = self.monotonized_central(t - np.roll(t, 1, 1), np.roll(t, -1, 1) - t)
            sy = self.monotonized_central(t - np.roll(t, 1, 0), np.roll(t, -1, 0) - t)
            if not self.periodic_x:
                sx[:, [0, -1]] = 0
            sy[[0, -1]] = 0
        elif order != 1:
            raise ValueError("Use donor-cell or limited second order")
        qe = np.empty_like(self.east)
        qs = np.empty_like(self.south)
        qe[:, 1:-1] = np.where(
            self.east[:, 1:-1] >= 0,
            t[:, :-1] + 0.5 * sx[:, :-1],
            t[:, 1:] - 0.5 * sx[:, 1:],
        )
        if self.periodic_x:
            seam = np.where(
                self.east[:, 0] >= 0,
                t[:, -1] + 0.5 * sx[:, -1],
                t[:, 0] - 0.5 * sx[:, 0],
            )
            qe[:, 0] = qe[:, -1] = seam
        else:
            qe[:, 0] = np.where(self.east[:, 0] >= 0, west, t[:, 0])
            qe[:, -1] = np.where(self.east[:, -1] >= 0, t[:, -1], east)
        qs[1:-1] = np.where(
            self.south[1:-1] >= 0, t[:-1] + 0.5 * sy[:-1], t[1:] - 0.5 * sy[1:]
        )
        qs[0] = np.where(self.south[0] >= 0, north, t[0])
        qs[-1] = np.where(self.south[-1] >= 0, t[-1], south)
        return qe, qs

    def rhs(self, t, boundary, order=1):
        qe, qs = self.face_states(t, boundary, order)
        # Difference form gives exactly zero for uniform t and matching inflow.
        rate = (
            -(
                self.east[:, 1:] * (qe[:, 1:] - t)
                - self.east[:, :-1] * (qe[:, :-1] - t)
                + self.south[1:] * (qs[1:] - t)
                - self.south[:-1] * (qs[:-1] - t)
            )
            / self.volume
        )
        external = float(
            np.sum(self.south[-1] * qs[-1]) - np.sum(self.south[0] * qs[0])
        )
        if not self.periodic_x:
            external += float(
                np.sum(self.east[:, -1] * qe[:, -1])
                - np.sum(self.east[:, 0] * qe[:, 0])
            )
        correction = float(np.sum(t * self.divergence))
        return rate, {
            "external_outward_K_m3_s": external,
            "divergence_correction_K_m3_s": correction,
        }

    def implicit(self, t, boundary, dt):
        require_state(t, self.volume.shape)
        started = perf_counter()
        if dt not in self.factors:
            system = (
                eye(self.matrix.shape[0], format="csc") - dt * self.matrix
            ).tocsc()
            self.factors[dt] = (system, splu(system))
            self.setup_seconds += perf_counter() - started
        system, lu = self.factors[dt]
        zero = np.zeros_like(t)
        b, _ = self.rhs(zero, boundary, 1)
        rhs = t.ravel() + dt * b.ravel()
        new = lu.solve(rhs).reshape(t.shape)
        residual = np.linalg.norm(system @ new.ravel() - rhs) / max(
            np.linalg.norm(rhs), 1e-30
        )
        self.max_linear_residual = max(self.max_linear_residual, float(residual))
        if residual > 1e-11 or not np.isfinite(new).all():
            raise RuntimeError("Implicit advection solve failed")
        _, budget = self.rhs(new, boundary, 1)
        return new, budget

    def incoming(self, boundary):
        """Only exterior donors with nonzero inward transport affect the bound."""
        if self.volume.ndim == 1:
            (values,) = boundary
            if not values.size and not hasattr(self, "outward"):
                return ()  # closed two-direction periodic diagnostic
            if values.shape != self.outward.shape or not np.isfinite(values).all():
                raise ValueError("Unsupported baseline boundary state")
            return (values[self.outward < 0],)
        west, east, north, south = boundary
        ny, nx = self.volume.shape
        if (
            west.shape != east.shape
            or west.shape != (ny,)
            or north.shape != south.shape
            or north.shape != (nx,)
            or not all(np.isfinite(a).all() for a in boundary)
        ):
            raise ValueError("Unsupported boundary tracer values")
        latitudes = (north[self.south[0] > 0], south[self.south[-1] < 0])
        if self.periodic_x:
            return latitudes
        return (*latitudes, west[self.east[:, 0] > 0], east[self.east[:, -1] < 0])

    def advance(
        self, t, duration, boundary, method, *, offset=0.0, cfl=0.8, max_step=None
    ):
        """Complete an interval exactly; boundary(seconds) is a prescribed face state."""
        if not np.isfinite(duration) or duration <= 0:
            raise ValueError("Positive duration required")
        if method not in ["explicit", "implicit", "muscl"]:
            raise ValueError("Unknown scheme")
        if not 0 < cfl <= (0.25 if method == "muscl" else 0.8):
            raise ValueError("CFL target outside validated bound")
        maximum = float(
            np.max(self.absolute_rate if method == "muscl" else self.inward_rate)
        )
        limit = duration if method == "implicit" or maximum == 0 else cfl / maximum
        if max_step is not None:
            if not np.isfinite(max_step) or max_step <= 0:
                raise ValueError("Positive maximum step required")
            limit = min(limit, max_step)
        n = max(1, int(np.ceil(duration / limit)))
        return self._advance_steps(t, duration, boundary, method, offset, n)

    def _advance_steps(self, t, duration, boundary, method, offset, n):
        """Integrate an admitted integer schedule with the original stage guards."""
        dt = duration / n
        require_state(t, self.volume.shape)
        if not np.isfinite(t).all():
            raise ValueError("Finite advection state required")
        state = np.array(t, copy=True)
        initial = state.copy()
        external = correction = 0.0
        min_before = float(state.min())
        max_before = float(state.max())
        bounds_min = min_before
        bounds_max = max_before

        def include(boundary_values):
            # Earlier inflow may persist, but a future donor cannot bound stage 1.
            nonlocal bounds_min, bounds_max
            for values in self.incoming(boundary_values):
                if values.size:
                    bounds_min = min(bounds_min, float(values.min()))
                    bounds_max = max(bounds_max, float(values.max()))

        def outside(values):
            return not (
                values.min() >= bounds_min - 2e-11
                and values.max() <= bounds_max + 2e-11
            )

        for k in range(n):
            begin = offset + k * dt
            end = offset + (k + 1) * dt
            if method == "implicit":
                g1 = boundary(end)
                include(g1)
                new, budget = self.implicit(state, g1, dt)
            else:
                g0 = boundary(begin)
                include(g0)
                rate, b0 = self.rhs(state, g0, 2 if method == "muscl" else 1)
                stage = state + dt * rate
                if outside(stage):
                    raise RuntimeError(
                        "Forward-Euler reconstruction stage violated the envelope"
                    )
                if method == "muscl":
                    g1 = boundary(end)
                    include(g1)
                    rate2, b1 = self.rhs(stage, g1, 2)
                    stage2 = stage + dt * rate2
                    if outside(stage2):
                        raise RuntimeError(
                            "Second forward-Euler stage violated the envelope"
                        )
                    new = 0.5 * state + 0.5 * stage2
                    budget = {name: 0.5 * (b0[name] + b1[name]) for name in b0}
                else:
                    new, budget = stage, b0
            if outside(new):
                raise RuntimeError(
                    "Advection created an extremum beyond initial/inflow envelope"
                )
            external += dt * budget["external_outward_K_m3_s"]
            correction += dt * budget["divergence_correction_K_m3_s"]
            state = new
        change = float(np.sum(self.volume * (state - initial)))
        scale = max(
            float(np.sum(self.volume * abs(state - initial))),
            abs(external),
            abs(correction),
            1.0,
        )
        return state, {
            "substeps": n,
            "dt_seconds": dt,
            "max_inward_CFL": float(np.max(self.inward_rate) * dt),
            "max_absolute_face_CFL": float(np.max(self.absolute_rate) * dt),
            "external_outward_K_m3": external,
            "divergence_correction_K_m3": correction,
            "content_change_K_m3": change,
            "budget_residual_K_m3": change + external - correction,
            "relative_budget_residual": float(
                abs(change + external - correction) / scale
            ),
            "minimum": float(state.min()),
            "maximum": float(state.max()),
        }


def spherical_transport(
    latitude, longitude, area, h, u, v, *, halo=2, radius=6371000.0, periodic_x=False
):
    """Shared spherical volume faces from supported earth-relative cell transports.

    Interior latitudes descend and longitudes increase. h/u/v include a full halo;
    no unsupported value is extrapolated. Open boundary normal flow uses both cells.
    """
    lat, lon = np.asarray(latitude), np.asarray(longitude)
    ny, nx = len(lat), len(lon)
    if ny < 2 or nx < 2 or not (np.all(np.diff(lat) < 0) and np.all(np.diff(lon) > 0)):
        raise ValueError("Need descending latitude and increasing longitude")
    if not (
        np.allclose(np.diff(lat), np.diff(lat)[0])
        and np.allclose(np.diff(lon), np.diff(lon)[0])
    ):
        raise ValueError("Uniform coordinates required")
    shape = (ny + 2 * halo, nx + 2 * halo)
    if any(np.shape(a) != shape for a in [h, u, v]) or halo < 1:
        raise ValueError("Full supported halo required")
    if not (
        np.isfinite(h).all()
        and (h > 0).all()
        and np.isfinite(u).all()
        and np.isfinite(v).all()
    ):
        raise ValueError("Missing circulation/H support")
    tx, ty = h * u, h * v
    east = (
        0.5
        * (
            tx[halo : halo + ny, halo - 1 : halo + nx]
            + tx[halo : halo + ny, halo : halo + nx + 1]
        )
        * radius
        * np.deg2rad(lat[0] - lat[1])
    )
    edges = np.r_[
        lat[0] + (lat[0] - lat[1]) / 2,
        (lat[:-1] + lat[1:]) / 2,
        lat[-1] - (lat[-2] - lat[-1]) / 2,
    ]
    south = (
        -0.5
        * (
            ty[halo - 1 : halo + ny, halo : halo + nx]
            + ty[halo : halo + ny + 1, halo : halo + nx]
        )
        * radius
        * np.cos(np.deg2rad(edges))[:, None]
        * np.deg2rad(lon[1] - lon[0])
    )
    return TransportGrid(
        np.asarray(area) * h[halo : halo + ny, halo : halo + nx],
        east,
        south,
        periodic_x,
    )


def face_boundary(halo_state, ny, nx, halo=2):
    """Prescribed boundary-face anomaly, linearly interpolated in space from baseline."""
    h = halo
    return (
        0.5 * (halo_state[h : h + ny, h - 1] + halo_state[h : h + ny, h]),
        0.5 * (halo_state[h : h + ny, h + nx - 1] + halo_state[h : h + ny, h + nx]),
        0.5 * (halo_state[h - 1, h : h + nx] + halo_state[h, h : h + nx]),
        0.5 * (halo_state[h + ny - 1, h : h + nx] + halo_state[h + ny, h : h + nx]),
    )
