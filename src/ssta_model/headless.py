"""Headless portable, non-integrating preflight and bounded E03d/E04f routes."""

import argparse
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model import b_case as b
from ssta_model import portable_audit, representative
from ssta_model.accepted_history import (
    CompactHistory,
    atomic_json,
    checked_path,
    exclusive_writer,
    file_records,
    recover_or_compute,
)
from ssta_model.data.scientific import absolute
from ssta_model.file_identity import digest as checksum
from ssta_model.monthly import MonthlyRunner
from ssta_model.monthly_audit import (
    REQUIRED,
    SOURCE_NAME,
    endpoint,
    monthly_contract,
    read,
)
from ssta_model.prospective import (
    HEMISPHERES,
    PHASES,
    admit,
    encode,
    runtime_guard,
    schedule,
)

ROOT = Path(__file__).resolve().parents[2]
LABELS = {"control": "L_control", "B0": "L0"}  # only the inherited fixture file layout


class Zero:
    enabled = False
    identity = {"enabled": False, "synthetic": "zero anomaly"}

    def __init__(self, active):
        self.active = active

    def __call__(self, i):
        if i not in (1, 2):
            raise ValueError("Invalid donor interval")
        return {SOURCE_NAME: np.where(self.active, 0.0, np.nan)}


def sample_sites(active):
    # The E02a-4 interior source cell also carries the independent CN check.
    if (
        active.ndim != 2
        or active.shape[0] <= 2
        or active.shape[1] <= 5
        or not active[2, 5]
    ):
        raise ValueError("Missing active source sample")
    return [dict(name="source", row=2, column=5)]


class AdmittedMonth(MonthlyRunner):
    """Use the admitted request rather than historical defaults."""

    def effective_case(self):
        effective = super().effective_case()
        if self.context["plan"].portable:
            effective["member"] = self.context["member"]
        return effective

    def _check_forcing(self):
        if (
            b.input_manifest(self.item, self.forcing_provider, self.h)
            != self.context["inputs"]
        ):
            raise ValueError("Changed prepared inputs")

    def _resolved(self, phase, backend):
        plan = self.context["plan"]
        if self.context["member"] != plan.member or self.preflight_only != (
            not plan.portable
        ):
            raise ValueError("Wrong member or execution mode")
        if self.control or not plan.portable:
            if self.prescribed_source_provider is not None:
                raise ValueError("Unexpected donor")
        elif (
            type(self.prescribed_source_provider) is not Zero
            or self.prescribed_source_provider.enabled is not False
            or self.prescribed_source_provider.active is not self.data["active"]
        ):
            raise ValueError("Wrong portable donor")
        if self.locations != (
            sample_sites(self.data["active"]) if plan.portable else []
        ):
            raise ValueError("Wrong sample sites")
        case = plan.case(phase, self.h)
        if (
            backend != case.backend
            or self.configuration_path != b.CONFIG
            or self.days != case.days
            or tuple(map(str, self.months)) != plan.months
        ):
            raise ValueError("Admitted request mismatch")
        return case


def runners(admission):
    plan = admission.plan

    frozen = admission.verify()
    result = {}
    for h in HEMISPHERES:
        item, f = admission.prepared[h]
        context = dict(
            plan=plan, member=plan.member, inputs=b.input_manifest(item, f, h)
        )
        for phase in PHASES:
            case = plan.case(phase, h)
            control = phase == "control"
            runner = AdmittedMonth(
                admission.root,
                context,
                item,
                h,
                control=control,
                days=case.days,
                configuration_path=b.CONFIG,
                forcing_provider=f,
                months=np.asarray(plan.months, dtype="datetime64[M]"),
                prescribed_source_provider=None
                if control or not plan.portable
                else Zero(item["data"]["active"]),
                b_case=case,
                preflight_only=not plan.portable,
                sites=sample_sites(item["data"]["active"]) if plan.portable else [],
            )
            admission.check_runner(runner, phase, h)
            result[LABELS[phase], h] = runner
    return result, frozen


def history_contract(root, out, months, real):
    calendar = np.asarray(months, dtype="datetime64[M]")
    ordinary = monthly_contract(root, out, calendar, [])
    refined = monthly_contract(root, out, calendar, ["2008-02"])

    def contract(key, audit):
        return (refined if real and key.startswith("L0/") else ordinary)(key, audit)

    return contract


class GuardedHistory(CompactHistory):
    def __init__(self, root, admission, rs, frozen, *, annual=False):
        self.admission = admission
        self.rs = rs
        self.initials = {}
        self.real = not admission.plan.portable
        months = representative.calendar(annual)
        if (annual and not self.real) or admission.plan.months[: len(months)] != months:
            raise ValueError("Wrong bounded execution calendar")
        self.layout = tuple(
            LABELS[k.split("/")[0]] + "/" + k.split("/", 1)[1] for k in schedule(months)
        )
        if admission.plan.order != schedule(admission.plan.months):
            raise ValueError("Wrong transaction order")
        out = root / "output"
        identity = dict(
            journal_version=3,
            experiment="E04f"
            if annual
            else "E03d"
            if self.real
            else "headless-portable-v1",
            member=admission.plan.member,
            execution=frozen,
            code={
                k: v
                for k, v in frozen["source"]["files"].items()
                if k.startswith("src/ssta_model/") and k.endswith(".py")
            },
            cases=self.effective(),
        )
        if self.real:
            identity["qualification"] = dict(
                bounds=["2008-02-01", "2009-02-01" if annual else "2008-04-01"],
                order=list(schedule(months)),
                verification=["B0/" + h + "/2008-02" for h in HEMISPHERES],
                reporting=getattr(rs["L0", "north"], "reporting", "full"),
                sampling="February B0 completed steps; otherwise monthly endpoints",
                controls="common half-day endpoints",
                sites={h: rs["L0", h].locations for h in HEMISPHERES},
            )
        self.seal = encode(identity)
        self.guard_runtime = runtime_guard(admission, rs)
        super().__init__(
            root,
            out,
            json.loads(self.seal),
            self.layout,
            history_contract(root, out, months, self.real),
        )

    def effective(self):
        cases = {
            LABELS[p] + "/" + h: self.admission.check_runner(
                self.rs[LABELS[p], h], p, h
            )
            for p in PHASES
            for h in HEMISPHERES
        }

        if self.real:
            for h in HEMISPHERES:
                cases["refinement/" + h] = self.admission.check_runner(
                    self.rs["fine", h], "B0", h, refinement=True
                )
        return cases

    def guard(self):
        self.guard_runtime()
        if self.order is not self.layout:
            raise ValueError("Changed transaction order")

    def provenance(self, phase, h):
        return dict(
            resolved_case=self.identity["cases"][phase + "/" + h],
            code_sha256=self.identity["code"],
            configuration_sha256=self.identity["execution"]["source"]["files"][
                b.CONFIG
            ],
            masked_advection=self.identity["execution"]["inputs"][h]["operator"],
        )

    def verified_prefix(self):
        self.guard()
        if (
            any(
                checksum(self.out / f"initial_{h}.nc") != value
                for h, value in self.initials.items()
            )
            or self.identity["execution"] != self.admission.verify()
            or self.seal != encode(self.identity)
            or self.effective() != self.identity["cases"]
        ):
            raise ValueError("Execution identity changed")

        count = super().verified_prefix()
        if count == len(self.order):
            representative.verify_membership(self)
        return count

    def accept(self, position, *args):
        self.guard()
        if self.count != position:
            raise ValueError("Wrong accepted prefix")

        return super().accept(position, *args, before_commit=self.guard)


def run(root, admission, hook=lambda *args: None):
    """Resume only a pinned portable history. A real plan never reaches a writer."""
    if not admission.plan.portable:
        raise ValueError("Real scientific admissions are preflight only")
    return _execute(root, admission, hook)


def qualify(root, admission, hook=lambda *args: None, *, reporting="full"):
    """Explicit, non-extensible E03d execution; never a general B launcher."""
    representative.check_plan(admission)
    return _execute(root, admission, hook, reporting=reporting)


def qualify_annual(root, admission, hook=lambda *args: None, *, reporting="full"):
    """Only February 2008 through January 2009, with February refinement."""
    representative.check_plan(admission)
    return _execute(root, admission, hook, annual=True, reporting=reporting)


def _execute(root, admission, hook, *, annual=False, reporting="full"):
    real = not admission.plan.portable
    if reporting not in ("full", "daily") or (not real and reporting != "full"):
        raise ValueError("Unsupported reporting cadence")
    verify = representative.verify if real else portable_audit.verify

    root = absolute(root)
    member = admission.plan.member
    months = np.asarray(admission.plan.months, dtype="datetime64[M]")
    out = root / "output"
    with exclusive_writer(out):
        if (
            real
            and not (out / "inputs.json").exists()
            and any(p.name != "writer.lock" for p in out.iterdir())
        ):
            raise ValueError("Expected fresh output or matching qualification history")
        rs, frozen = (
            representative.real_runners(admission, annual=annual)
            if real
            else runners(admission)
        )
        if real:
            for runner in rs.values():
                runner.reporting = reporting
        history = GuardedHistory(root, admission, rs, frozen, annual=annual)
        manifest = out / "inputs.json"
        if manifest.is_symlink():
            raise ValueError("Unsafe manifest")
        started = (out / "committed").exists() or (out / "accepted").exists()
        if not started and not manifest.exists():
            atomic_json(manifest, history.identity)
        if read(manifest) != history.identity:
            raise ValueError(
                "Stale portable execution manifest or incompatible qualification"
            )
        initials = {}
        for h in HEMISPHERES:
            d = rs["L0", h].data
            path = out / f"initial_{h}.nc"
            zero = np.where(d["active"], 0.0, np.nan)
            initial = xr.Dataset(
                {
                    "temperature_anomaly": (
                        ("latitude", "longitude"),
                        zero,
                        {"units": "K"},
                    )
                },
                coords={k: d[k] for k in ("latitude", "longitude")},
                attrs=dict(
                    time=admission.plan.months[1] + "-01", hemisphere=h, member=member
                ),
            )
            if path.is_symlink():
                raise ValueError("Unsafe initial state")
            if not started and not path.exists():
                initial.to_netcdf(path)
            with xr.open_dataset(path) as saved:
                xr.testing.assert_identical(initial, saved)
            initials[h] = checksum(path)
        history.initials = initials
        hook("restart", 0)
        prefix = history.verified_prefix()
        for position, key in enumerate(history.order[prefix:], prefix):
            phase, h, label = key.split("/")
            i = position // (len(PHASES) * len(HEMISPHERES)) + 1
            if label != admission.plan.months[i]:
                raise ValueError("Wrong transaction month")
            r = rs[phase, h]
            folder = out / key

            dependencies = {}

            def state(which, index):
                path = (
                    out / which / h / str(months[index]) / "states.nc"
                    if index
                    else out / f"initial_{h}.nc"
                )

                name = str(path.relative_to(root))
                if index:
                    dependencies[name] = history.dependency(name)
                else:
                    if checksum(checked_path(root, name)) != initials[h]:
                        raise ValueError("Changed initial state")
                    dependencies[name] = initials[h]
                return endpoint(path)

            previous = state(phase, i - 1)
            cb, ca = (
                (None, None)
                if r.control
                else (state("L_control", i - 1), state("L_control", i))
            )

            def check_bracket():
                for name, value in dependencies.items():
                    if checksum(checked_path(root, name)) != value:
                        raise ValueError("Changed state or control endpoint")
                if real and b.fingerprint(previous) != b.fingerprint(
                    state(phase, i - 1)
                ):
                    raise ValueError("Changed initial endpoint")
                if r.control:
                    if cb is not None or ca is not None:
                        raise ValueError("Unexpected control dependency")
                else:
                    for index, field in ((i - 1, cb), (i, ca)):
                        path = (
                            out / "L_control" / h / str(months[index]) / "states.nc"
                            if index
                            else out / f"initial_{h}.nc"
                        )
                        if field is None or b.fingerprint(field) != b.fingerprint(
                            endpoint(path)
                        ):
                            raise ValueError("Mismatched control endpoints")

            def compute(path):
                hook("before", position)
                history.guard()
                check_bracket()
                result = r.month(
                    i,
                    previous,
                    cb,
                    ca,
                    path,
                    provenance=history.provenance(phase, h),
                    completed_states=not real or (i == 1 and not r.control),
                )
                np.testing.assert_array_equal(endpoint(path / "states.nc"), result)
                hook("created", position)

            def validate(path):
                hook("validation", position)
                check_bracket()
                return verify(path, r, i, previous, cb, ca, history.identity)

            audit, mode = recover_or_compute(
                root, folder, REQUIRED, out / "interrupted", compute, validate
            )
            proof = folder / "independent_physical_audit.json"
            if not proof.exists():
                atomic_json(proof, audit)
            if read(proof) != audit:
                raise ValueError("Changed independent audit")
            verification = {}
            if real and i == 1 and not r.control:
                history.guard()
                check_bracket()
                verification = representative.refine(history, key, r, previous, cb, ca)
                check_bracket()
            records = file_records(root, folder)
            hook("validated", position)
            history.accept(
                position,
                records,
                dependencies,
                verification,
                audit,
            )
            hook(mode, position)
        if history.verified_prefix() != len(history.order):
            raise ValueError("Incomplete history")
        return history


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("portable", "preflight", "e03d", "e04f"))
    parser.add_argument("--backend", required=True, choices=("numpy", "native"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cache", type=Path)
    parser.add_argument(
        "--pin",
        type=Path,
        help="trusted implementation JSON for an existing native build",
    )
    parser.add_argument(
        "--reporting",
        choices=("full", "daily"),
        default="full",
        help="Experimental daily detail only for real bounded runs",
    )
    args = parser.parse_args()
    if args.reporting != "full" and args.mode not in ("e03d", "e04f"):
        parser.error("Daily reporting requires e03d or e04f")
    root = absolute(args.output)
    fixture = None
    if args.mode == "portable":
        from ssta_model.qualification import inputs

        fixture = inputs
    admission = admit(
        ROOT,
        args.backend,
        fixture=fixture,
        cache=args.cache,
        expected=read(args.pin) if args.pin else None,
    )
    if admission.kernel is not None:
        print(encode(admission.kernel.implementation), flush=True)
    if args.mode != "preflight":
        execute = {"portable": run, "e03d": qualify, "e04f": qualify_annual}
        history = execute[args.mode](
            root,
            admission,
            **({"reporting": args.reporting} if args.reporting != "full" else {}),
        )
        print(f"Verified {history.count} accepted transactions")
    else:
        rs, frozen = runners(admission)
        record = dict(
            execution=frozen,
            cases={
                f"{p}/{h}": admission.check_runner(rs[LABELS[p], h], p, h)
                for p in PHASES
                for h in HEMISPHERES
            },
        )
        admission.verify()
        with exclusive_writer(root):
            path = root / "preflight.json"
            if path.exists():
                raise FileExistsError(path)
            atomic_json(path, record)


if __name__ == "__main__":
    main()
