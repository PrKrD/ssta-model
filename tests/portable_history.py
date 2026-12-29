"""Two real calendar months, no archived data or historical experiment destination."""

import json
import sys
from dataclasses import replace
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
from ssta_model.boundary_consistency import code_records
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.prepare import checksum
from ssta_model.fixed_layer_baseline import MonthlyRunner
from ssta_model.long_historical_reference import (
    REQUIRED,
    endpoint,
    monthly_contract,
)
from ssta_model.portable_audit import verify as verify
from ssta_model.prescribed_subsurface_experiment import SOURCE_NAME

if __package__:
    from .scientific_inputs import inputs
else:  # standalone crash/restart subprocess
    from scientific_inputs import inputs

ROOT = Path(__file__).resolve().parents[1]
MONTHS = np.arange("2008-01", "2008-04", dtype="datetime64[M]")
ORDER = [
    f"{phase}/{h}/{m}"
    for m in MONTHS[1:]
    for h in ("north", "south")
    for phase in ("L_control", "L0")
]


def read(path):
    return json.loads(path.read_bytes())


class Zero:
    enabled = False
    identity = {"enabled": False, "synthetic": "zero anomaly"}

    def __init__(self, active):
        self.active = active

    def __call__(self, i):
        if i not in (1, 2):
            raise ValueError("Invalid donor interval")
        return {SOURCE_NAME: np.where(self.active, 0.0, np.nan)}


def resolve(phase, h, backend, days):
    # Reuse frozen numerical settings, never request a short historical B case.
    c = b.resolve(ROOT, phase, h, days, backend)
    return replace(
        c,
        phase="synthetic-" + phase,
        clock="Feb-Mar 2008 synthetic",
        forcing="synthetic Annual24",
        circulation="synthetic/wet-core",
    )


class Portable(MonthlyRunner):
    """Only substitute labelled inputs, clock and sample sites, not month()."""

    def effective_case(self):
        return dict(super().effective_case(), member=self.context["member"])

    def _locations(self):
        return [dict(name="source", row=2, column=5)]

    def _resolved(self, phase, backend):
        assert self.configuration_path == b.CONFIG and self.days in (0.5, 0.25)
        np.testing.assert_array_equal(self.months, MONTHS)
        return resolve(phase, self.h, backend, self.days)

    def _check_forcing(self):
        if (
            b.input_manifest(self.item, self.forcing_provider, self.h)
            != self.context["inputs"]
        ):
            raise ValueError("Changed prepared inputs")


def runners(native=None, member="one", days=0.5):
    kernel = load_kernel(native)[0] if native else None
    result = {}
    for h in ("north", "south"):
        item, f = inputs(h, kernel)
        context = {"member": member, "inputs": b.input_manifest(item, f, h)}
        for phase in ("L_control", "L0"):
            control = phase == "L_control"
            c = resolve(
                "control" if control else "B0", h, "native" if native else "numpy", days
            )
            result[phase, h] = Portable(
                ROOT,
                context,
                item,
                h,
                control=control,
                days=c.days,
                configuration_path=b.CONFIG,
                forcing_provider=f,
                months=MONTHS,
                prescribed_source_provider=None
                if control
                else Zero(item["data"]["active"]),
                b_case=c,
            )
    return result


def journal(root, rs, member):
    out = root / "output"
    identity = dict(
        adapter=checksum(Path(__file__)),
        experiment="E02a4-synthetic-v1",
        member=member,
        code=code_records(ROOT),
        cases={p + "/" + h: r.effective_case() for (p, h), r in rs.items()},
    )
    return AcceptedHistory(
        root, out, identity, ORDER, monthly_contract(root, out, MONTHS, [])
    )


def run(root, member="one", native=None, hook=lambda *args: None, *, session=None):
    out = root / "output"
    with exclusive_writer(out):
        if session is None:
            rs = runners(native, member)
            history = journal(root, rs, member)
        else:
            rs, history = session(root, member)
        manifest = out / "inputs.json"
        started = (out / "committed").exists() or (out / "accepted").exists()
        if not started and not manifest.exists():
            atomic_json(manifest, history.identity)
        if read(manifest) != history.identity:
            raise AssertionError("Stale portable execution manifest")
        for h in ("north", "south"):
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
                attrs=dict(time="2008-02-01", hemisphere=h, member=member),
            )
            if not started and not path.exists():
                initial.to_netcdf(path)
            with xr.open_dataset(path) as saved:
                xr.testing.assert_identical(initial, saved)
        hook("restart", 0)
        prefix = history.verified_prefix()
        for position, key in enumerate(history.order[prefix:], prefix):
            phase, h, label = key.split("/")
            i = 1 + position // 4
            r = rs[phase, h]
            folder = out / key

            def state(which, index):
                return endpoint(
                    out / which / h / str(MONTHS[index]) / "states.nc"
                    if index
                    else out / f"initial_{h}.nc"
                )

            previous = state(phase, i - 1)
            cb, ca = (
                (None, None)
                if r.control
                else (state("L_control", i - 1), state("L_control", i))
            )

            def compute(path):
                hook("before", position)
                result = r.month(i, previous, cb, ca, path, completed_states=True)
                np.testing.assert_array_equal(endpoint(path / "states.nc"), result)
                hook("created", position)

            def validate(path):
                hook("validation", position)
                return verify(path, r, i, previous, cb, ca, history.identity)

            audit, mode = recover_or_compute(
                root, folder, REQUIRED, out / "interrupted", compute, validate
            )
            proof = folder / "independent_physical_audit.json"
            if not proof.exists():
                atomic_json(proof, audit)
            assert read(proof) == audit
            hook("validated", position)
            _, deps, _ = history.contract(key, audit)
            history.accept(
                position,
                file_records(root, folder),
                {name: checksum(root / name) for name in deps},
                {},
                audit,
            )
            hook(mode, position)
        assert history.verified_prefix() == len(ORDER)
        return history


if __name__ == "__main__":
    run(Path(sys.argv[1]))
