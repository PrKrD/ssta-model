"""Maintained Annual24 pair. Separate the execution policy from historical journals."""

import json
import os
import platform
import subprocess
from functools import partial
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter

import numpy as np
import scipy

from ssta_model import prospective, representative
from ssta_model.core.accelerated import Direct, advance50, select
from ssta_model.file_identity import digest
from ssta_model.headless import LABELS, ROOT
from ssta_model.services import Interactive, Service, configure, scientific_month

HEMS = prospective.HEMISPHERES


class Annual:
    """One paired year, February 2008–January 2009, with owned snapshots in K."""

    def __init__(
        self,
        directory,
        *,
        backend="auto",
        service="scientific",
        restart=None,
        restart_cache=None,
        qualification=False,
    ):
        self._service = Service(service)
        if backend not in ("auto", "D", "C", "R"):
            raise ValueError("Choose auto, C, D or R")
        if not __debug__:
            raise RuntimeError("Run scientific checks without -O")
        if backend == "R" and self.service != Service.VERIFICATION:
            raise ValueError("Historical R requires verification")
        self.directory = Path(directory).resolve()
        self.directory.mkdir(parents=True)
        expected = None
        if restart_cache is not None and restart is None:
            raise ValueError("Cache override requires checkpoint")
        if restart is not None:
            if self.service != Service.SCIENTIFIC:
                raise ValueError("Only scientific checkpoints can resume")
            path, pin = restart
            if digest(path) != pin:
                raise ValueError("Checkpoint digest mismatch")
            with np.load(path, allow_pickle=False) as data:
                saved = json.loads(str(data["identity"]))
                expected = saved["execution"]["native"]["implementation"]
                self._index = int(data["index"])
                cache = Path(str(data["cache"]))
                if restart_cache is not None:
                    cache = Path(restart_cache).absolute()
                elif not cache.is_absolute():
                    cache = Path(path).absolute().parent / cache
                if (
                    data["index"].shape != ()
                    or data["index"].dtype.kind not in "iu"
                    or len(set(data.files)) != len(data.files)
                ):
                    raise ValueError("Invalid checkpoint structure")
                states = {
                    k: data[k]
                    for k in data.files
                    if k not in ("identity", "index", "cache")
                }

        else:
            cache = self.directory / "native"
            self._index = 0
        try:
            a = prospective.admit(
                ROOT,
                "native",
                cache=cache,
                expected=expected,
                qualification=qualification,
            )
        except (OSError, subprocess.SubprocessError) as error:
            raise RuntimeError(
                "Check signed scientific inputs, Git checkout and strict native cc build; no solver fallback"
            ) from error
        self._cache = cache
        self._admission = a
        self._backend, kernel = select(backend, a.kernel, self.directory)
        self._kernel = kernel
        rs, frozen = representative.real_runners(a, annual=True)
        self._runners = {}
        self._solvers = {}
        self._states = {}
        cases = {}
        for h in HEMS:
            for phase, label in LABELS.items():
                key = phase + "/" + h
                r = rs[label, h]
                cases[label + "/" + h] = a.check_runner(r, phase, h)
                configure(r, self.service)
                if self.backend != "R" and not r.control:
                    r.grid.verify_transport(r.data)
                    r.grid.kernel = kernel
                    r.grid.advance = partial(advance50, r.grid)
                self._runners[key] = r
                self._solvers[key] = None if self.backend == "R" else Direct()
                self._states[key] = np.where(r.data["active"], 0.0, np.nan)
        self._guard = prospective.runtime_guard(a, self._runners)
        self._policy = dict(
            transport="strict Stream SIMD" if self.backend == "D" else "native",
            calendar="2008-02 through 2009-01",
            python=platform.python_version(),
            backend=self.backend,
            service=self.service.value,
            hours=12,
            coupling="ABA",
            cfl=0.25 if self.backend == "R" else 0.5,
            solver="CG64" if self.backend == "R" else "Direct LU64",
            precision="float64",
            machine=platform.machine(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            stream=kernel.identity if self.backend == "D" else None,
        )
        self._identity = dict(
            policy=self._policy,
            execution=frozen,
            cases=cases,
            qualification=dict(reporting="full"),
            code={
                k: v
                for k, v in frozen["source"]["files"].items()
                if k.endswith(".py") and k.startswith("src/")
            },
            months=representative.calendar(True)[1:],
        )
        self._manifest = prospective.encode(self._identity)
        if restart is not None:
            if (
                prospective.encode(saved) != self._manifest
                or set(states) != set(self._states)
                or not 1 <= self._index < 12
            ):
                raise ValueError("Incompatible checkpoint")
            for key, x in states.items():
                if (
                    x.dtype != np.float64
                    or np.isinf(x).any()
                    or not np.array_equal(
                        np.isfinite(x), self._runners[key].data["active"]
                    )
                ):
                    raise ValueError("Invalid checkpoint state")
            self._states = states
        (self.directory / "identity.json").write_text(self._manifest)
        self._sessions = (
            {
                k: Interactive(r, self._solvers[k], self._states[k])
                for k, r in self._runners.items()
            }
            if self.service == Service.INTERACTIVE
            else {}
        )
        self._busy = False
        self._remaining = 0

    @property
    def backend(self):
        return self._backend

    @property
    def service(self):
        return self._service

    @property
    def completed(self):
        return self._index

    @property
    def factors(self):
        return sum(
            s is not None and s.matrix is not None for s in self._solvers.values()
        )

    def snapshot(self, phase="B0", hemisphere="north"):
        key = phase + "/" + hemisphere
        if self._sessions:
            return self._sessions[key].snapshot()
        return self._states[key].copy()

    def checkpoint(self, name):
        """Keep the original native build alongside the checkpoint and pin its digest."""
        if (
            self.service != Service.SCIENTIFIC
            or self._busy
            or not 1 <= self.completed < 12
            or Path(name).name != name
        ):
            raise ValueError("Need a completed scientific month and a filename")
        self.check()
        path = self.directory / name
        with NamedTemporaryFile(dir=self.directory, delete=False) as file:
            np.savez_compressed(
                file,
                cache="native"
                if self._cache == self.directory / "native"
                else str(self._cache),
                identity=self._manifest,
                index=self.completed,
                **self._states,
            )
        try:
            os.link(file.name, path)
        finally:
            os.unlink(file.name)
        return path, digest(path)

    def check(self):
        self._guard()
        if self.backend == "D":
            self._kernel.check()
        if (self.directory / "identity.json").read_text() != self._manifest:
            raise ValueError("Changed annual identity")
        self._admission.verify()

    def _verify_month(self, key, i, initial, before, after):
        r = self._runners[key]
        solver = self._solvers[key]
        name = LABELS[key.split("/")[0]] + "/" + r.h
        folder = self.directory / name / str(r.months[i])
        identity = self._identity
        meta = dict(
            resolved_case=identity["cases"][name],
            code_sha256=identity["code"],
            configuration_sha256=identity["execution"]["source"]["files"][
                r.configuration_path
            ],
            masked_advection=identity["execution"]["inputs"][r.h]["operator"],
            policy=self._policy,
        )
        end = r.month(
            i,
            initial,
            before,
            after,
            folder,
            provenance=meta,
            completed_states=i == 1 and not r.control,
            evaluation=solver,
        )
        start = perf_counter()
        audit = representative.verify(
            folder, r, i, initial, before, after, identity, evaluation=solver
        )
        np.testing.assert_array_equal(
            representative.endpoint(folder / "states.nc"), end
        )
        (folder / "audit.json").write_text(prospective.encode(audit))
        return end, dict(
            representative.read(folder / "performance.json"),
            audit_seconds=perf_counter() - start,
        )

    def advance(self):
        """One interactive B0 interval on both grids; return steps left this month.

        Prepare each control bracket at month entry. A control snapshot thus
        shows the following donor endpoint, not an instantaneous control.
        """
        if self.service != Service.INTERACTIVE or self._busy or self.completed >= 12:
            raise ValueError("Need a live interactive trajectory")
        self._busy = True
        self._guard()
        if not self._remaining:
            if self.backend == "D":
                self._kernel.check()
            for h in HEMS:
                control = self._sessions["control/" + h]
                before = control.snapshot()
                control.begin(self.completed + 1)
                while control.remaining:
                    control.advance()
                self._sessions["B0/" + h].begin(
                    self.completed + 1, before, control.snapshot()
                )
        for h in HEMS:
            sim = self._sessions["B0/" + h]
            sim.advance()
        self._remaining = sim.remaining
        if not self._remaining:
            self._index += 1
        self._busy = False
        return self._remaining

    def month(self, *, observe=None):
        """Advance both pairs. Scientific observe(phase, hemisphere, interval, K)."""
        if self._busy or self.completed >= 12:
            raise ValueError("Trajectory busy, failed or complete")
        if observe is not None and self.service != Service.SCIENTIFIC:
            raise ValueError("Completed-field callbacks require scientific reporting")
        if self.service == Service.INTERACTIVE:
            while self.advance():
                pass
            return {
                key: dict(solves=sim.pieces, steps=sim.steps, cfl=sim.cfl)
                for key, sim in self._sessions.items()
            }
        self._busy = True
        self._guard()
        if self.backend == "D":
            self._kernel.check()
        i = self.completed + 1
        rows = {}
        for h in HEMS:
            before = self._states["control/" + h]
            for phase in LABELS:
                key = phase + "/" + h
                r = self._runners[key]
                # The shared coupling loop checks the operator before each month.
                initial = self._states[key]
                cb, ca = (
                    (None, None)
                    if r.control
                    else (before, self._states["control/" + h])
                )
                if self.service == Service.SCIENTIFIC:
                    end, row = scientific_month(
                        r,
                        self._solvers[key],
                        i,
                        initial,
                        cb,
                        ca,
                        observe=partial(observe, phase, h) if observe else None,
                    )
                else:
                    end, row = self._verify_month(key, i, initial, cb, ca)
                self._states[key] = end
                rows[key] = row
        self._guard()
        self._index = i
        self._busy = False
        return rows
