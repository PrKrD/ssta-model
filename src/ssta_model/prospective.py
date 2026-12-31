"""Prospective paired B0 admission, not a trajectory driver or replay command."""

import hashlib
import json
import subprocess
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from ssta_model import b_case as b
from ssta_model.core import higher_order_coupling, preview
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.annual24 import AnnualForcing, historical_months
from ssta_model.data.scientific import absolute, extract, products, verified_products
from ssta_model.file_identity import bounded_path, digest
from ssta_model.physics.masked_advection import OPERATOR
from ssta_model.physics.paired_exchange import paired_exchange

# Independent E02b fixture SHA-256 without environment, backend or code metadata.
PORTABLE = {
    "north": "341bdfd69b603f37d5b8b0c404cf0727cf0e64793301e96b25dfe2414fde64b9",
    "south": "3502bbe6db36dc57cf76eb1b3ea30e269ed90c00dba9759d5cdfc4647d9e9340",
}
HEMISPHERES = ("north", "south")
PHASES = ("control", "B0")


def encode(value):
    return json.dumps(value, sort_keys=True, allow_nan=False)


def schedule(months):
    return tuple(
        f"{phase}/{h}/{month}"
        for month in months[1:]
        for h in HEMISPHERES
        for phase in PHASES
    )


@dataclass(frozen=True)
class Plan:
    cases: tuple[b.Case, ...]
    months: tuple[str, ...]
    order: tuple[str, ...]
    portable: bool
    member: str

    def case(self, phase, h):
        if phase not in PHASES or h not in HEMISPHERES:
            raise ValueError("Unsupported prospective case")
        return self.cases[2 * HEMISPHERES.index(h) + PHASES.index(phase)]

    def record(self):
        return dict(
            **asdict(self),
            status="synthetic qualification"
            if self.portable
            else "prospective admission only",
            variable="fixed late-winter layer potential-temperature anomaly (K)",
            depth="geographically varying, time fixed (m)",
            parent="V04-B settings; corrected operator, not replay",
            boundary="B0 uses both same-member control endpoints; control has no transport or obduction",
            donor="zero incoming anomaly for B0; no donor for control",
            bounds=[
                self.months[1] + "-01T00:00:00",
                str(np.datetime64(self.months[-1]) + 1) + "-01T00:00:00",
            ],
            sampling="completed coupling states, monthly tendencies and ledgers"
            if self.portable
            else "monthly endpoints and tendencies; no publication",
            solver=dict(
                rho=1025.0,
                cp=3990.0,
                cg_atol=0.0,
                maxiter=500,
                relative_limit=1e-10,
                budget_limit=1e-6,
            ),
        )


def resolve(root, backend, *, portable=False, member="one", days=0.5, period=None):
    cfg = b.frozen_config(absolute(root))
    if (
        type(portable) is not bool
        or not isinstance(member, str)
        or not member
        or days != cfg["numerics"]["coupling_days"]
    ):
        raise ValueError("Expected paired half-day admission and named member")
    cases = []
    for h in HEMISPHERES:
        for phase in PHASES:
            c = b.resolve_settings(cfg, phase, h, days, backend)
            if portable:
                c = replace(
                    c,
                    phase="synthetic-" + phase,
                    clock="Feb-Mar 2008 synthetic",
                    forcing="synthetic Annual24",
                    circulation="synthetic/wet-core",
                )
            cases.append(c)
    sim = cfg["simulation"]
    first = np.datetime64(sim["first_month"], "M")
    months = tuple(map(str, first + np.arange(-1, 2 if portable else sim["intervals"])))
    if not portable and months[-1] != sim["last_month"]:
        raise ValueError("Inconsistent monthly bounds")
    if period is not None and not portable:
        months = historical_months(*period)
        cases = [b.dated(c, months) for c in cases]
    return Plan(tuple(cases), months, schedule(months), portable, member)


def inventory(root, portable):
    package = bounded_path(absolute(root), "src/ssta_model")
    files = {}
    for path in package.rglob("*"):
        if path.is_symlink():
            raise ValueError("Symlink in execution source")
        if path.suffix in (".py", ".c", ".h", ".so", ".dylib", ".pyd"):
            files[str(path.relative_to(root))] = digest(path)
    for name in [b.CONFIG] + (
        [
            "tests/scientific_inputs.py",
            "tests/portable_history.py",
            "experiments/e03a.py",
        ]
        if portable
        else []
    ):
        files[name] = digest(bounded_path(root, name))
    if files[b.CONFIG] != b.CONFIG_SHA:
        raise ValueError("Configuration changed")
    return files


def source(root, portable, qualification):
    """Match exact Git blobs, including the complete package source set."""
    if Path(__file__).resolve() != root / "src/ssta_model/prospective.py":
        raise ValueError("Imported package is not the selected checkout")

    def git(*args, stdin=None):
        return subprocess.check_output(
            ["git", "-C", str(root), *args], input=stdin, text=True
        ).strip()

    revision = git("rev-parse", "HEAD")
    files = inventory(root, portable)
    tree = git("write-tree") if qualification else revision
    lines = git(
        "ls-tree",
        "-r",
        tree,
        "--",
        "src/ssta_model",
        *[k for k in files if not k.startswith("src/")],
    )
    expected = {}
    for line in lines.splitlines():
        meta, name = line.split("\t")
        if Path(name).suffix in (".py", ".c", ".h", ".so", ".dylib", ".pyd", ".toml"):
            expected[name] = meta.split()[-1]
    observed = git(
        "hash-object", "--stdin-paths", stdin="\n".join(files) + "\n"
    ).splitlines()
    if dict(zip(files, observed, strict=True)) != expected:
        raise ValueError("Execution sources differ from Git inventory")
    return dict(
        revision=revision,
        qualification_tree=tree if qualification else None,
        files=files,
    )


def native(cache, expected):
    """New builds require an empty private cache. A hit needs a trusted external pin."""
    cache = absolute(cache)
    if cache.exists():
        if not expected:
            raise ValueError("Unpinned native cache")
        target = bounded_path(cache, "verified-v2/" + expected["build"] + ".dylib")
        if digest(target) != expected["binary"] or list(
            target.parent.glob("*.dylib")
        ) != [target]:
            raise ValueError("Substituted native binary")
    elif expected:
        raise ValueError("Missing pinned build")
    else:
        cache.mkdir(parents=True, exist_ok=False)
    kernel, build = load_kernel(cache)
    if expected and kernel.implementation != expected:
        raise ValueError("Incompatible native build")
    return kernel, {k: build[k] for k in ("implementation", "compiler", "flags")}


def input_record(item, forcing, h, portable):
    grid = item["grid"]
    d = item["data"]
    if (
        type(forcing) is not AnnualForcing
        or grid.operator_identity()["scheme"] != OPERATOR
    ):
        raise ValueError("Unsupported operator or forcing")
    grid.verify_transport(d)
    m = b.input_manifest(item, forcing, h)
    if portable:
        clean = dict(
            m,
            operator={
                k: v
                for k, v in m["operator"].items()
                if k not in ("sources", "backend", "numpy")
            },
        )
        # Rebuild platform-dependent trigonometric coefficients locally.
        from ssta_model.physics.horizontal_diffusion import build_diffusion

        geometry = build_diffusion(
            d["latitude"], d["longitude"], d["area"], d["H"], d["active"], 1.0
        )
        rebuilt = b.input_manifest(dict(item, geometry=geometry), forcing, h)
        for key in ("matrices", "diffusion"):
            if clean.pop(key) != rebuilt[key]:
                raise ValueError("Incorrect portable geometry")
        if hashlib.sha256(encode(clean).encode()).hexdigest() != PORTABLE[h]:
            raise ValueError("Changed portable scientific fields")
    else:
        m["products"] = products(h)
        if forcing.first_index:
            m["first_forcing_index"] = forcing.first_index
    expected = paired_exchange(grid, d["area"], d["H"])
    if item["exchange"]["graph_identity"] != grid.graph_identity:
        raise ValueError("Changed graph")
    for key, v in expected.items():
        if isinstance(v, np.ndarray) and b.fingerprint(
            item["exchange"][key]
        ) != b.fingerprint(v):
            raise ValueError("Changed exchange")
    m["exchange"] = {
        k: b.fingerprint(v) for k, v in expected.items() if isinstance(v, np.ndarray)
    }
    m["initial"] = b.fingerprint(np.where(d["active"], 0.0, np.nan))
    return m


@dataclass(frozen=True)
class Admission:
    root: Path
    plan: Plan
    prepared: dict
    kernel: object
    manifest: str

    def verify(self):
        saved = json.loads(self.manifest)
        files = saved["source"]["files"]
        if inventory(self.root, "experiments/e03a.py" in files) != files or encode(
            self.plan.record()
        ) != encode(saved["request"]):
            raise ValueError("Execution source, configuration or schedule changed")
        if (self.kernel is None) != (saved["native"] is None):
            raise ValueError("Changed native backend")
        if self.kernel is not None:
            impl = saved["native"]["implementation"]
            path = absolute(self.kernel.library._name)
            if (
                self.kernel.implementation != impl
                or digest(path) != impl["binary"]
                or absolute(path.with_suffix(".sha256")).read_text() != impl["binary"]
            ):
                raise ValueError("Native build changed")
        for h in HEMISPHERES:
            if not self.plan.portable:
                verified_products(self.root, h)
            item, f = self.prepared[h]
            if item["grid"].kernel is not self.kernel or encode(
                input_record(item, f, h, self.plan.portable)
            ) != encode(saved["inputs"][h]):
                raise ValueError("Changed prepared input")
        return saved

    def check_runner(self, runner, phase, h, *, refinement=False):
        """Compare actual MonthlyRunner settings, not just serialized requests."""
        case = self.plan.case(phase, h)
        if refinement:
            if self.plan.portable or phase != "B0":
                raise ValueError("Only real B0 has a refinement case")
            case = b.resolve(self.root, phase, h, 0.25, case.backend)
        item, f = self.prepared[h]
        s = runner.s
        if (
            runner.root != self.root
            or runner.case != case
            or runner.h != h
            or runner.days != case.days
            or runner.control != (phase == "control")
            or runner.item is not item
            or runner.data is not item["data"]
            or runner.forcing_provider is not f
            or runner.grid.kernel is not self.kernel
            or s.geometry.kernel is not self.kernel
            or runner.configuration_path != b.CONFIG
            or tuple(map(str, runner.months)) != self.plan.months
            or (s.relative_limit, s.budget_limit, s.maxiter) != (1e-10, 1e-6, 500)
            or higher_order_coupling.SCHEMES["c2"] != (case.method, case.splitting)
            or preview.ADVECTION_CFL != case.cfl
        ):
            raise ValueError("Requested and effective cases differ")
        runner.grid.verify_transport(item["data"])
        s.check_operator()
        effective = runner.effective_case()
        if any(effective[k] != v for k, v in asdict(case).items()) or effective[
            "donor"
        ] != ("disabled" if phase == "control" else "zero anomaly"):
            raise ValueError("Effective case mismatch")
        return effective


def runtime_guard(admission, runners):
    """Pin the validated objects for this execution, not another process or run."""
    # Static arrays only: native reconstruction scratch and mutable solver
    # systems, diagnostics and evolving states must remain writable.
    bindings = []
    arrays = {}

    def protect(array):
        # Protect the exposed view and ndarray bases, not just the last slice.
        while isinstance(array, np.ndarray) and id(array) not in arrays:
            array.setflags(write=False)
            arrays[id(array)] = array
            array = array.base

    def bind(owner, names):
        fields = owner if isinstance(owner, dict) else vars(owner)
        for key in names:
            value = fields[key]
            bindings.append((fields, key, value))
            protect(value)

    def static(owner):
        fields = owner if isinstance(owner, dict) else vars(owner)
        bind(
            fields,
            [
                k
                for k, v in fields.items()
                if isinstance(v, np.ndarray) and k not in ("_sx", "_sy", "_q", "_bins")
            ],
        )

    def geometry(g):
        static(g)
        bind(g, ("matrix", "line_matrix", "kernel"))
        for matrix in (g.matrix, g.line_matrix):
            static(matrix)

    def transport(grid):
        static(grid)
        bind(grid, ("kernel", "connectivity", "slope_neighbours"))
        static(grid.connectivity)
        for array in grid.slope_neighbours:
            protect(array)

    for h, (item, forcing) in admission.prepared.items():
        bind(admission.prepared, (h,))
        bind(item, ("data", "geometry", "grid", "exchange"))
        static(item["data"])
        static(item["exchange"])
        static(forcing)
        bind(forcing, ("first_index",))
        geometry(item["geometry"])
        transport(item["grid"])

    settings = {}
    for key, r in runners.items():
        bind(runners, (key,))
        bind(
            r,
            (
                "case",
                "s",
                "grid",
                "months",
                "item",
                "data",
                "forcing_provider",
                "prescribed_source_provider",
                "context",
            ),
        )
        bind(r.s, ("geometry", "additional_rate"))
        static(r.s)
        geometry(r.s.geometry)
        transport(r.grid)
        if r.prescribed_source_provider is not None:
            bind(r.prescribed_source_provider, ("active",))
        settings[key] = runtime_settings(r)

    kernel = admission.kernel
    if kernel is not None:
        library = kernel.library
        implementation = kernel.implementation.copy()
        path = Path(library._name)
        stamp = binary_stamp(path)

    def check():
        if any(
            key not in fields or fields[key] is not value
            for fields, key, value in bindings
        ) or any(array.flags.writeable for array in arrays.values()):
            raise ValueError("Changed admitted object or writable scientific array")
        if kernel is not None and (
            kernel.library is not library
            or kernel.implementation != implementation
            or binary_stamp(path) != stamp
        ):
            raise ValueError("Changed active native implementation")
        for key, expected in settings.items():
            if runtime_settings(runners[key]) != expected:
                raise ValueError("Changed effective execution settings")

    return check


def binary_stamp(path):
    stat = path.lstat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def runtime_settings(r):
    s = r.s
    return (
        r.root,
        r.h,
        r.control,
        r.days,
        r.preflight_only,
        getattr(r, "reporting", "full"),
        r.configuration_path,
        r.context.get("member"),
        getattr(r.prescribed_source_provider, "enabled", None),
        s.method,
        s.gamma,
        s.rho_cp,
        s.rtol,
        s.relative_limit,
        s.budget_limit,
        s.maxiter,
        higher_order_coupling.SCHEMES["c2"],
        preview.ADVECTION_CFL,
        tuple(tuple(site.items()) for site in r.locations),
    )


def admit(
    root,
    backend,
    *,
    fixture=None,
    member="one",
    cache=None,
    expected=None,
    qualification=False,
    period=None,
):
    """Read-only scientific admission. No integration, writer or implicit paths."""
    root = absolute(root)
    portable = fixture is not None
    # The archived external adapter has three additional source commitments.
    external = False
    if portable:
        from ssta_model.qualification import inputs

        external = fixture is not inputs
    original = source(root, external, qualification)
    plan = resolve(root, backend, portable=portable, member=member, period=period)
    if (backend == "native") != (cache is not None) or (
        backend == "numpy" and expected is not None
    ):
        raise ValueError("Backend and build request disagree")
    kernel, build = native(cache, expected) if cache is not None else (None, None)
    prepared = {}
    records = {}
    for h in HEMISPHERES:
        if portable:
            item, f = fixture(h, kernel)
        else:
            first = int(period is not None)
            labels = np.array(plan.months[first:], dtype="datetime64[M]")
            item, f = extract(root, h, labels, kernel, first_index=first)
        prepared[h] = (item, f)
        records[h] = input_record(item, f, h, portable)
    manifest = encode(
        dict(source=original, request=plan.record(), inputs=records, native=build)
    )
    admission = Admission(root, plan, prepared, kernel, manifest)
    admission.verify()
    return admission
