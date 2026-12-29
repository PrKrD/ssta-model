"""Headless paired qualification and non-integrating scientific preflight."""

import argparse
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model import b_case as b
from ssta_model.accepted_history import (
    AcceptedHistory,
    atomic_json,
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
from ssta_model.prospective import HEMISPHERES, PHASES, admit, encode, schedule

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


class GuardedHistory(AcceptedHistory):
    def __init__(self, root, admission, rs, frozen):
        self.admission = admission
        self.rs = rs
        self.initials = {}
        self.layout = tuple(
            LABELS[k.split("/")[0]] + "/" + k.split("/", 1)[1]
            for k in admission.plan.order
        )
        if admission.plan.order != schedule(admission.plan.months):
            raise ValueError("Wrong transaction order")
        out = root / "output"
        identity = dict(
            experiment="headless-portable-v1",
            member=admission.plan.member,
            execution=frozen,
            code={
                k: v
                for k, v in frozen["source"]["files"].items()
                if k.startswith("src/ssta_model/") and k.endswith(".py")
            },
            cases=self.effective(),
        )
        self.seal = encode(identity)
        super().__init__(
            root,
            out,
            identity,
            self.layout,
            monthly_contract(
                root, out, np.asarray(admission.plan.months, dtype="datetime64[M]"), []
            ),
        )

    def effective(self):
        return {
            LABELS[p] + "/" + h: self.admission.check_runner(
                self.rs[LABELS[p], h], p, h
            )
            for p in PHASES
            for h in HEMISPHERES
        }

    def guard(self):
        if (
            any(
                checksum(self.out / f"initial_{h}.nc") != value
                for h, value in self.initials.items()
            )
            or self.order != self.layout
            or self.identity["execution"] != self.admission.verify()
            or self.seal != encode(self.identity)
            or self.effective() != self.identity["cases"]
            or encode(read(self.out / "inputs.json")) != self.seal
        ):
            raise ValueError("Execution identity changed")

    def verified_prefix(self):
        self.guard()
        return super().verified_prefix()

    def accept(self, position, *args):
        if self.verified_prefix() != position:
            raise ValueError("Wrong accepted prefix")
        return super().accept(position, *args, before_commit=self.guard)


def run(root, admission, hook=lambda *args: None):
    """Resume only a pinned portable history. A real plan never reaches a writer."""
    if not admission.plan.portable:
        raise ValueError("Real scientific admissions are preflight only")
    from ssta_model.portable_audit import verify

    root = absolute(root)
    member = admission.plan.member
    months = np.asarray(admission.plan.months, dtype="datetime64[M]")
    out = root / "output"
    with exclusive_writer(out):
        rs, frozen = runners(admission)
        history = GuardedHistory(root, admission, rs, frozen)
        manifest = out / "inputs.json"
        if manifest.is_symlink():
            raise ValueError("Unsafe manifest")
        started = (out / "committed").exists() or (out / "accepted").exists()
        if not started and not manifest.exists():
            atomic_json(manifest, history.identity)
        if read(manifest) != history.identity:
            raise ValueError("Stale portable execution manifest")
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
            i = admission.plan.months.index(label)
            r = rs[phase, h]
            folder = out / key

            dependencies = {}

            def state(which, index):
                path = (
                    out / which / h / str(months[index]) / "states.nc"
                    if index
                    else out / f"initial_{h}.nc"
                )

                dependencies[str(path.relative_to(root))] = checksum(path)
                return endpoint(path)

            previous = state(phase, i - 1)
            cb, ca = (
                (None, None)
                if r.control
                else (state("L_control", i - 1), state("L_control", i))
            )

            def check_bracket():
                for name, value in dependencies.items():
                    if checksum(root / name) != value:
                        raise ValueError("Changed state or control endpoint")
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
                result = r.month(i, previous, cb, ca, path, completed_states=True)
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
            records = file_records(root, folder)
            hook("validated", position)
            history.accept(
                position,
                records,
                dependencies,
                {},
                audit,
            )
            hook(mode, position)
        if history.verified_prefix() != len(history.order):
            raise ValueError("Incomplete history")
        return history


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("portable", "preflight"))
    parser.add_argument("--backend", required=True, choices=("numpy", "native"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cache", type=Path)
    parser.add_argument(
        "--pin",
        type=Path,
        help="trusted implementation JSON for an existing native build",
    )
    args = parser.parse_args()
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
    if args.mode == "portable":
        history = run(root, admission)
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
