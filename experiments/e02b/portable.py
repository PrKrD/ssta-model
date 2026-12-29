"""Time the unchanged E02a-4 experiment in fresh disposable directories."""

import sys
import time
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import numpy as np
import xarray as xr

from ssta_model import accepted_history as journal
from ssta_model import fixed_layer_baseline as monthly
from ssta_model.analysis.transport_verification import ProbeGrid
from ssta_model.core import diffusion, preview, solver_diagnostics
from ssta_model.physics.masked_advection import MaskedMUSCL
from tests import portable_history as fixture
from tests.test_portable_history import compare

from .common import Clock, sample, save


def instrument(stack, clock):
    def wrap(obj, key, label):
        original = getattr(obj, key)

        def timed(*args, **kwargs):
            with clock.scope(label):
                return original(*args, **kwargs)

        stack.enter_context(patch.object(obj, key, timed))

    for obj, labels in [
        (
            fixture,
            dict(
                runners="setup",
                resolve="resolve",
                inputs="inputs",
                load_kernel="load",
                build_diffusion="geometry",
                verify="audit",
                endpoint="reload",
                atomic_json="publish_json",
                code_records="source_scan",
            ),
        ),
        (
            monthly,
            dict(
                code_records="source_scan",
                write_json="json",
                implicit_increments="cell_thermal",
                advance_month="split",
            ),
        ),
        (monthly.MonthlyRunner, dict(month="month", effective_case="admit")),
        (monthly.StageMonitor, dict(sample="monitor")),
        (monthly.CellProbe, dict(rhs="cell_rhs", step="cell_step")),
        (ProbeGrid, dict(rhs="probe_rhs")),
        (
            MaskedMUSCL,
            dict(
                rhs="rhs", reconstructed_faces="trace", step="step", __init__="packing"
            ),
        ),
        (preview.MonthlyInflow, dict(substep="boundary_driver")),
        (diffusion.DiffusionStepper, dict(step="thermal")),
        (diffusion, dict(cg="cg", splu="lu")),
        (solver_diagnostics, dict(solver_record="solver_record")),
        (journal.AcceptedHistory, dict(accept="commit", verified_prefix="prefix")),
        (
            journal,
            dict(
                atomic_json="publish_json",
                checksum="journal_hash",
                durable_files="flush",
            ),
        ),
        (xr.Dataset, dict(to_netcdf="netcdf")),
        (xr, dict(open_dataset="open_dataset")),
        (np, dict(percentile="percentile")),
    ]:
        for key, label in labels.items():
            wrap(obj, key, label)


def inventory(root):
    sizes = {}
    for path in root.rglob("*"):
        if not path.is_file():
            continue
        name = path.relative_to(root).parts[0]
        if name in ("L0", "L_control"):
            name += "/" + path.name
        st = path.stat()
        sizes.setdefault(name, Counter()).update(
            files=1, logical=st.st_size, allocated=512 * st.st_blocks
        )
    return sizes


def performance(h):
    rows = {}
    for k in h.order:
        p = h.out / k
        solves = fixture.read(p / "solves.json")
        adv = fixture.read(p / "advection.json")
        rows[k] = dict(
            **fixture.read(p / "performance.json"),
            iterations=sum(x["iterations"] for x in solves),
            solves=len(solves),
            assemblies=sum(not x["matrix_reused"] for x in solves),
            rhs=2 * sum(x["substeps"] for x in adv),
        )
    return rows


class Cut(Exception):
    pass


def bench(out, backend, i, start):
    rows = {"startup": time.perf_counter() - start, "backend": backend, "i": i}
    out.mkdir()
    cache = out / "kernel" if backend == "c" else None
    if cache:
        (_, build), rows["compile"] = sample(lambda: fixture.load_kernel(cache))
        rows["build"] = build
        assert build["compiled"]
        (_, loaded), rows["cached"] = sample(lambda: fixture.load_kernel(cache))
        assert (
            not loaded["compiled"]
            and loaded["implementation"] == build["implementation"]
        )
    paths = {}
    for tag in ("plain", "profile") if i % 2 == 0 else ("profile", "plain"):
        clock = Clock()
        with ExitStack() as stack:
            if tag == "profile":
                instrument(stack, clock)

            def execute():
                with clock.scope("other"):
                    return fixture.run(out / tag, native=cache)

            h, rows[tag] = sample(execute)
        paths[tag] = h
        if tag == "profile":
            assert abs(sum(clock.seconds.values()) - rows[tag]["wall"]) < 1e-4
            rows.update(exclusive=clock.seconds, calls=clock.calls)
    compare(paths["plain"], paths["profile"])
    rows["months"] = performance(paths["plain"])
    rows["storage"] = inventory(paths["plain"].out)
    _, rows["prefix"] = sample(paths["plain"].verified_prefix)
    _, rows["complete"] = sample(lambda: fixture.run(out / "plain", native=cache))

    def stop(event, position):
        if position == 3 and event.startswith("computed"):
            raise Cut

    def first():
        try:
            fixture.run(out / "resume", native=cache, hook=stop)
        except Cut:
            return
        raise AssertionError("Expected cut")

    _, rows["feb"] = sample(first)
    h, rows["march"] = sample(lambda: fixture.run(out / "resume", native=cache))
    compare(paths["plain"], h)
    assert rows["calls"]["rhs"] == sum(m["rhs"] for m in rows["months"].values())
    assert rows["calls"].get("trace", 0) == (
        3 * rows["calls"]["rhs"] if backend == "numpy" else 0
    )
    save(out / "record.json", rows)


if __name__ == "__main__":
    bench(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), float(sys.argv[4]))
