"""Symmetric implicit finite-volume solve, separated from input/output and forcing."""

import hashlib

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import LinearOperator, cg, splu

from ssta_model.physics.advection import require_state

from .solver_diagnostics import solver_record


def _signature(*arrays):
    digest = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a)
        digest.update(str((a.shape, a.dtype.str)).encode())
        digest.update(a.view(np.uint8))
    return digest.digest()


def _sparse_parts(m):
    return m.shape, m.data, m.indices, m.indptr


class DiffusionStepper:
    def __init__(
        self,
        geometry,
        depth,
        area,
        rho,
        cp,
        gamma,
        *,
        rtol=1e-12,
        maxiter=500,
        relative_limit=1e-10,
        budget_limit=1e-6,
        additional_rate=None,
        diagnostics=None,
        method="backward_euler",
    ):
        if not (
            np.isfinite(rho)
            and rho > 0
            and np.isfinite(cp)
            and cp > 0
            and np.isfinite(gamma)
            and gamma >= 0
        ):
            raise ValueError(
                "Positive rho/cp and nonnegative gamma are required for an SPD system"
            )
        if np.shape(depth) != geometry.shape or np.shape(area) != geometry.shape:
            raise ValueError("Invalid thermal field shape")
        self.geometry = geometry
        self.native_mass = (np.asarray(area) * depth).ravel()[geometry.active]
        self.native_area = np.asarray(area).ravel()[geometry.active]
        self.rho_cp = rho * cp
        self.gamma = gamma
        self.rtol = rtol
        self.maxiter = maxiter
        self.relative_limit = relative_limit
        self.budget_limit = budget_limit
        self.systems = {}
        self.diagnostics = diagnostics
        if method not in ["backward_euler", "crank_nicolson"]:
            raise ValueError("Unknown implicit integration method")
        self.method = method
        self.additional_rate = None
        if additional_rate is not None:
            rate = np.array(additional_rate, dtype="f8", copy=True)
            if rate.shape != geometry.shape or not np.all(
                np.isfinite(rate.ravel()[geometry.active])
                & (rate.ravel()[geometry.active] >= 0)
            ):
                raise ValueError(
                    "Additional damping must be finite nonnegative s-1 on active cells"
                )
            rate.setflags(write=False)
            self.additional_rate = rate
            self.additional_mass_rate = geometry.reduce(rate, self.native_mass)

        self._operator = self._operator_signature()
        self._built = {}

    def _operator_signature(self):
        g = self.geometry
        return _signature(
            g.shape,
            g.active,
            g.mapping,
            g.mass,
            g.area,
            g.left,
            g.right,
            g.conductance,
            *_sparse_parts(g.matrix),
            *_sparse_parts(g.line_matrix),
            self.native_area,
            self.native_mass,
            self.gamma,
            self.rho_cp,
            *(
                ()
                if self.additional_rate is None
                else (self.additional_rate, self.additional_mass_rate)
            ),
        )

    def check_operator(self):
        """Once at coupling admission, not inside each linear iteration or stage."""
        if (
            self._operator != self._operator_signature()
            or self.systems.keys() != self._built.keys()
        ):
            raise ValueError("Changed thermal operator or stale systems")
        for key, (matrix, preconditioner) in self.systems.items():
            original, factor, signature, _ = self._built[key]
            if (
                matrix is not original
                or preconditioner is not factor
                or signature != _signature(*_sparse_parts(matrix))
            ):
                raise ValueError("Stale thermal matrix or factorisation")

    def step(self, temperature, forcing, dt, *, evaluation=None):
        if self.diagnostics is not None:
            from time import perf_counter

            started = perf_counter()
            setup_seconds = 0.0
        g = self.geometry
        require_state(temperature, g.shape)
        forcing = np.asarray(forcing, dtype="f8")
        if temperature.shape != g.shape or forcing.shape != g.shape:
            raise ValueError("Diffusion state/forcing shapes differ from the geometry")
        if not np.isfinite(dt) or dt <= 0:
            raise ValueError("Invalid timestep")
        if (
            not np.isfinite(np.asarray(temperature).ravel()[g.active]).all()
            or not np.isfinite(np.asarray(forcing).ravel()[g.active]).all()
        ):
            raise ValueError("Non-finite active temperature or forcing")
        old = g.reduce(temperature, self.native_mass) / g.mass
        source = g.reduce(forcing, self.native_area) / self.rho_cp
        if self.method == "backward_euler":
            theta = 1.0
            key = dt  # Retain original cache keys and arithmetic for the default.
            diagonal = g.mass / dt + g.area * self.gamma / self.rho_cp
            if self.additional_rate is not None:
                diagonal = diagonal + self.additional_mass_rate
            rhs = (g.mass * old / dt + source) / g.area
        elif self.method == "crank_nicolson":
            theta = 0.5
            key = (self.method, dt)
            relaxation = g.area * self.gamma / self.rho_cp
            if self.additional_rate is not None:
                relaxation = relaxation + self.additional_mass_rate
            rhs = (
                g.mass * old / dt - 0.5 * (g.exchange(old) + relaxation * old) + source
            ) / g.area
        else:
            raise ValueError("Unknown implicit integration method")
        reused = key in self.systems
        if not reused:
            if self.diagnostics is not None:
                setup_started = perf_counter()
            if self.method == "crank_nicolson":
                diagonal = g.mass / dt + 0.5 * relaxation
            scale = diags(1 / g.area)
            matrix = (scale @ (theta * g.matrix + diags(diagonal)) @ scale).tocsr()
            line = (scale @ (theta * g.line_matrix + diags(diagonal)) @ scale).tocsc()
            inverse = splu(line, permc_spec="NATURAL", diag_pivot_thresh=0)
            preconditioner = LinearOperator(
                matrix.shape, matvec=inverse.solve, dtype="f8"
            )
            if evaluation is not None:
                evaluation.prepare(matrix, inverse)
            self.systems[key] = (matrix, preconditioner)
            values = matrix.diagonal()
            self._built[key] = (
                matrix,
                preconditioner,
                _signature(*_sparse_parts(matrix)),
                (values.min(), values.max()),
            )
            if self.diagnostics is not None:
                setup_seconds = perf_counter() - setup_started
        matrix, preconditioner = self.systems[key]
        iterations = 0

        def count(_):
            nonlocal iterations
            iterations += 1

        solve = cg if evaluation is None else evaluation.solve
        x, info = solve(
            matrix,
            rhs,
            x0=g.area * old,
            M=preconditioner,
            rtol=self.rtol,
            atol=0,
            maxiter=self.maxiter,
            callback=count,
        )
        if info != 0 and self.diagnostics is None:
            raise RuntimeError(
                f"Diffusion CG failed: info={info}, iterations={iterations}"
            )
        new = x / g.area
        average = new if self.method == "backward_euler" else 0.5 * (old + new)
        # Face differences give physical flux closure without cancellation of L's row sum.
        residual = (
            self.rho_cp
            * (g.mass * (new - old) / dt + g.exchange(average) - source)
            / g.area
            + self.gamma * average
        )
        if self.additional_rate is not None:
            residual = (
                residual + self.rho_cp * self.additional_mass_rate * average / g.area
            )
        denominator = np.linalg.norm(self.rho_cp * rhs)
        relative = (
            float(np.linalg.norm(residual) / denominator)
            if denominator
            else float(np.linalg.norm(residual))
        )
        maximum = float(np.max(abs(residual)))
        rejected = (
            info != 0
            or not np.isfinite(new).all()
            or relative > self.relative_limit
            or maximum > self.budget_limit
        )
        if self.diagnostics is not None:
            solve_seconds = perf_counter() - started
            record = solver_record(
                self,
                matrix,
                rhs,
                x,
                old,
                new,
                source,
                residual,
                dt,
                diagonal_range=self._built[key][3],
            )
            record.update(
                iterations=iterations,
                cg_status=int(info),
                rejected=bool(rejected),
                wall_seconds=solve_seconds,
                diagnostics_seconds=perf_counter() - started - solve_seconds,
                physical_norm_relative_residual=relative,
                cg_rtol=self.rtol,
                cg_atol=0.0,
                physical_relative_limit=self.relative_limit,
                physical_maximum_limit_W_m2=self.budget_limit,
                implicit_method=self.method,
                matrix_setup_seconds=setup_seconds,
                matrix_reused=reused,
            )
            if evaluation is not None:
                evaluation.describe(record)
                iterations = record["iterations"]
            self.diagnostics(record)
        if info != 0:
            raise RuntimeError(
                f"Diffusion CG failed: info={info}, iterations={iterations}"
            )
        if evaluation is not None:
            evaluation.bound(new, relative, maximum)
        elif (
            not np.isfinite(new).all()
            or relative > self.relative_limit
            or maximum > self.budget_limit
        ):
            raise RuntimeError(
                f"Diffusion budget verification failed: relative={relative:.3g}, maximum={maximum:.3g} W m-2"
            )
        return g.expand(new), {
            "solver_iterations": iterations,
            "solver_relative_residual": relative,
            "maximum_budget_residual_w_m2": maximum,
        }

    def ledger_temperature(self, old, new):
        """Actual stage temperature on the original reduced control volumes."""
        if self.method == "backward_euler":
            return new
        g = self.geometry
        before = g.reduce(old, self.native_mass) / g.mass
        after = g.reduce(new, self.native_mass) / g.mass
        return g.expand(0.5 * (before + after))
