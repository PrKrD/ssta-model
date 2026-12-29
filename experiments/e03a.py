"""E03a qualification adapter to the existing E02a-4 fixture, not a new runner."""

import json
import sys
from pathlib import Path

import numpy as np

from ssta_model import b_case as b
from ssta_model.prospective import HEMISPHERES, PHASES, admit, encode
from tests import portable_history as fixture

ROOT = Path(__file__).resolve().parents[1]
LABELS = {"control": "L_control", "B0": "L0"}  # only the inherited fixture file layout


class BoundPortable(fixture.Portable):
    def _resolved(self, phase, backend):
        if not self.control and (
            type(self.prescribed_source_provider) is not fixture.Zero
            or self.prescribed_source_provider.active is not self.data["active"]
        ):
            raise ValueError("Wrong portable donor")
        plan = self.context["plan"]
        case = plan.case(phase, self.h)
        if (
            backend != case.backend
            or self.configuration_path != b.CONFIG
            or self.days != case.days
            or tuple(map(str, self.months)) != plan.months
        ):
            raise ValueError("Portable request mismatch")
        return case


def runners(admission):
    plan = admission.plan
    if not plan.portable:
        raise ValueError("Synthetic adapter only")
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
            runner = BoundPortable(
                ROOT,
                context,
                item,
                h,
                control=control,
                days=case.days,
                configuration_path=b.CONFIG,
                forcing_provider=f,
                months=np.asarray(plan.months, dtype="datetime64[M]"),
                prescribed_source_provider=None
                if control
                else fixture.Zero(item["data"]["active"]),
                b_case=case,
            )
            admission.check_runner(runner, phase, h)
            result[LABELS[phase], h] = runner
    return result, frozen


class GuardedHistory(fixture.AcceptedHistory):
    def __init__(self, root, admission, rs, frozen):
        self.admission = admission
        self.rs = rs
        self.layout = tuple(
            LABELS[k.split("/")[0]] + "/" + k.split("/", 1)[1]
            for k in admission.plan.order
        )
        if self.layout != tuple(fixture.ORDER):
            raise ValueError("Wrong transaction order")
        out = root / "output"
        identity = dict(
            experiment="E03a-portable",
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
            fixture.monthly_contract(root, out, fixture.MONTHS, []),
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
            self.order != self.layout
            or self.identity["execution"] != self.admission.verify()
            or self.seal != encode(self.identity)
            or self.effective() != self.identity["cases"]
            or encode(fixture.read(self.out / "inputs.json")) != self.seal
        ):
            raise ValueError("Execution identity changed")

    def verified_prefix(self):
        self.guard()
        return super().verified_prefix()

    def accept(self, position, *args):
        if self.verified_prefix() != position:
            raise ValueError("Wrong accepted prefix")
        return super().accept(position, *args)


def run(root, admission, hook=lambda *args: None):
    def session(root, member):
        rs, frozen = runners(admission)
        return rs, GuardedHistory(root, admission, rs, frozen)

    return fixture.run(root, admission.plan.member, session=session, hook=hook)


if __name__ == "__main__":
    # Run only the portable qualification; never accept an ocean case here.
    destination = Path(sys.argv[1])
    if not destination.is_absolute():
        raise ValueError("Absolute output path required")
    admission = admit(ROOT, "numpy", fixture=fixture.inputs)
    history = run(destination, admission)
    print(
        json.dumps(
            {"accepted": history.verified_prefix(), "member": admission.plan.member}
        )
    )
