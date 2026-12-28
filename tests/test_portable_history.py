"""Portable production-path regression; only disposable synthetic destinations."""

import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
import xarray as xr

from ssta_model import accepted_history as ah
from ssta_model import fixed_layer_baseline as baseline
from tests.portable_history import (
    MONTHS,
    ORDER,
    REQUIRED,
    ROOT,
    checksum,
    endpoint,
    journal,
    monthly_contract,
    read,
    run,
    runners,
    verify,
)


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    return run(tmp_path_factory.mktemp("portable"))


def compare(left, right, *, backend=False):
    assert left.verified_prefix() == right.verified_prefix() == 8
    for key in ORDER:
        a, b = left.out / key, right.out / key
        ra, rb = (read(h.marker(key)) for h in (left, right))
        for field in ("files", "dependencies", "verification_files"):
            assert set(ra[field]) == set(rb[field])
        for file in ("states.nc", "tendencies.nc"):
            with xr.open_dataset(a / file) as x, xr.open_dataset(b / file) as y:
                xr.testing.assert_identical(x, y)
                if file == "states.nc":
                    np.testing.assert_array_equal(
                        np.diff(x.temperature_anomaly, axis=0),
                        np.diff(y.temperature_anomaly, axis=0),
                    )
        for file in REQUIRED + ["independent_physical_audit.json"]:
            if file.endswith(".nc"):
                continue
            u, v = read(a / file), read(b / file)
            if file == "performance.json":
                u, v = (
                    {k: x for k, x in rec.items() if not k.endswith("_seconds")}
                    for rec in (u, v)
                )
            if file == "execution.json":
                for rec in (u, v):
                    rec.pop("threads")
                    if backend:
                        rec["masked_advection"].pop("backend")
                        c = rec["resolved_case"]
                        c.pop("backend")
                        if c["advection"]:
                            c["advection"].pop("backend")
            if file in ("advection.json", "solves.json"):
                for row in u + v:
                    for k in (
                        "wall_seconds",
                        "diagnostics_seconds",
                        "matrix_setup_seconds",
                        "matrix_reused",
                    ):
                        row.pop(k, None)
            assert u == v, file


def test_portable_monthly_runner(reference, tmp_path):
    assert reference.verified_prefix() == 8
    assert len(list(reference.out.rglob("states.nc"))) == 8
    assert len(list((reference.out / "committed").rglob("*.json"))) == 8
    if not shutil.which("cc"):
        pytest.skip("C compiler unavailable")

    def stop(event, i):
        if event.startswith("computed") and i == 3:
            raise Interrupted

    with pytest.raises(Interrupted):
        run(tmp_path / "native", native=tmp_path / "kernel", hook=stop)
    other = run(tmp_path / "native", native=tmp_path / "kernel")
    compare(reference, other, backend=True)


class Interrupted(Exception):
    pass


def test_recovery_matrix(reference, tmp_path, monkeypatch):
    def interrupt(name, index):
        def stop(event, i):
            if (event, i) == (name, index):
                raise Interrupted

        with pytest.raises(Interrupted):
            run(tmp_path, hook=stop)

    h = journal(tmp_path, runners(), "one")
    interrupt("before", 0)
    assert h.verified_prefix() == 0
    candidate = h.out / ORDER[0]
    real_write = baseline.write_json
    real_nc = xr.Dataset.to_netcdf
    for failure in ("execution", "incomplete", "state"):

        def write(p, obj):
            real_write(p, obj)
            if failure == "execution" and p.name == "execution.json":
                raise Interrupted

        def nc(dataset, path, *args, **kwargs):
            if failure == "incomplete":
                path.write_bytes(b"partial")
            else:
                real_nc(dataset, path, *args, **kwargs)
            raise Interrupted

        with monkeypatch.context() as m:
            m.setattr(baseline, "write_json", write)
            m.setattr(xr.Dataset, "to_netcdf", nc)
            with pytest.raises(Interrupted):
                run(tmp_path)
        assert h.verified_prefix() == 0 and candidate.exists()
        assert (candidate / "states.nc").exists() == (failure != "execution")
    interrupt("created", 0)
    assert len(list((h.out / "interrupted").glob("*_accounting.json"))) == 3
    saved = checksum(candidate / "states.nc")
    interrupt("validation", 0)
    interrupt("validated", 0)
    assert h.verified_prefix() == 0 and not h.marker(ORDER[0]).exists()
    atomic = ah.atomic_json

    def cut(path, obj):
        if "committed" in path.relative_to(h.out).parts:
            raise Interrupted
        atomic(path, obj)

    with monkeypatch.context() as m:
        m.setattr(ah, "atomic_json", cut)
        with pytest.raises(Interrupted):
            run(tmp_path)
    assert h.marker(ORDER[0]).is_file() and h.verified_prefix() == 0
    interrupt("reused_complete_candidate", 0)
    assert checksum(candidate / "states.nc") == saved
    assert h.verified_prefix() == 1
    interrupt("computed_missing_or_incomplete_case", 1)
    assert h.verified_prefix() == 2
    interrupt("computed_missing_or_incomplete_case", 3)
    assert h.verified_prefix() == 4
    with monkeypatch.context() as m:
        original = ah.verify_files

        def during(root, records):
            original(root, records)
            raise Interrupted

        m.setattr(ah, "verify_files", during)
        with pytest.raises(Interrupted):
            run(tmp_path)
    assert h.verified_prefix() == 4
    before = [checksum(h.marker(key)) for key in ORDER[:4]]
    resumed = run(tmp_path)
    assert before == [checksum(h.marker(key)) for key in ORDER[:4]]
    compare(reference, resumed)


def test_process_exit_lock_and_member(reference, tmp_path):
    root = tmp_path / "fresh"
    script = ROOT / "tests/portable_history.py"
    env = {
        "PATH": os.environ["PATH"],
        "PYTHONPATH": str(ROOT / "src"),
        "HOME": str(tmp_path),
    }

    def child(program):
        return subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                "import sys,os;sys.path.insert(0,sys.argv[1]);from portable_history import run,Path;root=Path(sys.argv[2]);"
                + program,
                str(script.parent),
                str(root),
            ],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )

    with ah.exclusive_writer(root / "output"):
        result = child("run(root)")
        assert result.returncode and "ActiveWriter" in result.stderr
        assert not (root / "output/accepted").exists()
    result = child(
        "run(root,hook=lambda event,i: os._exit(47) if i==3 and event.startswith('computed') else None)"
    )
    assert result.returncode == 47, result.stderr
    h = journal(root, runners(), "one")
    assert h.verified_prefix() == 4
    old = [checksum(h.marker(key)) for key in ORDER[:4]]
    result = child("run(root)")
    assert result.returncode == 0, result.stderr
    assert old == [checksum(h.marker(key)) for key in ORDER[:4]]
    compare(reference, h)
    with pytest.raises(AssertionError):
        run(root, member="two")
    assert h.verified_prefix() == 8
    alternate = tmp_path / "independent"

    def stop(event, i):
        if event.startswith("computed"):
            raise Interrupted

    with pytest.raises(Interrupted):
        run(alternate, member="two", hook=stop)
    second = journal(alternate, runners(member="two"), "two")
    assert second.verified_prefix() == 1
    assert not h.marker(ORDER[0]).samefile(second.marker(ORDER[0]))
    assert read(second.marker(ORDER[0]))["identity"]["member"] == "two"


@pytest.mark.parametrize(
    "fault",
    "gamma kappa cg_rtol cfl method days backend precision operator hemisphere phase forcing_identity donor month control source code rejected cg CFL budget nonfinite copied wrong_bracket closure".split(),
)
def test_reject_unaccepted(reference, tmp_path, fault):
    r = runners()["L0", "north"]
    folder = tmp_path / "candidate"
    shutil.copytree(reference.out / ORDER[1], folder)
    (folder / "independent_physical_audit.json").unlink()
    previous = endpoint(reference.out / "initial_north.nc")
    following = endpoint(reference.out / ORDER[0] / "states.nc")
    file = "execution.json"
    if fault == "CFL":
        file = "advection.json"
    if fault in ("rejected", "cg"):
        file = "solves.json"
    if fault == "budget":
        file = "budget.json"
    obj = read(folder / file)
    if fault == "CFL":
        obj[0]["max_absolute_face_CFL"] = 0.5
    elif fault == "cg":
        obj[0]["cg_status"] = 1
    elif fault == "rejected":
        obj[0]["rejected"] = True
    elif fault == "budget":
        obj["whole_step_relative_budget"] = 1
    elif fault == "control":
        obj["control"] = True
    elif fault == "month":
        obj["month"] = "2008-03"
    elif fault == "source":
        obj["prescribed_source_identity"] = {"enabled": True}
    elif fault == "code":
        obj["code_sha256"] = {}
    elif fault == "wrong_bracket":
        following = previous
    elif fault == "copied":
        shutil.copyfile(reference.out / ORDER[0] / "states.nc", folder / "states.nc")
    elif fault in ("nonfinite", "closure"):
        import netCDF4

        with netCDF4.Dataset(folder / "states.nc", "r+") as data:
            data["temperature_anomaly"][-1, 2, 5] = (
                np.nan if fault == "nonfinite" else 1.0
            )
    else:
        obj["resolved_case"][fault] = "wrong"
    (folder / file).write_text(json.dumps(obj))
    with pytest.raises((ValueError, AssertionError)):
        ah.recover_or_compute(
            tmp_path,
            folder,
            REQUIRED,
            tmp_path / "interrupted",
            lambda p: pytest.fail("recomputed rejected science"),
            lambda p: verify(
                p, r, 1, previous, previous, following, reference.identity
            ),
        )
    assert folder.exists() and not (tmp_path / "interrupted").exists()


def test_refinement_contract(reference, tmp_path):
    key = ORDER[0]
    folder = tmp_path / key
    shutil.copytree(reference.out / key, folder)
    proof = read(folder / "independent_physical_audit.json")
    contract = monthly_contract(tmp_path, tmp_path, MONTHS, ["2008-02"])
    with pytest.raises(FileNotFoundError):
        contract(key, proof)
    ref = tmp_path / "numerical_verification" / key
    from ssta_model import b_case
    from ssta_model.analysis.expanded_cnes_transport import comparison
    from ssta_model.analysis.targeted_convergence import cumulative
    from ssta_model.long_historical_reference import audit_case
    from ssta_model.targeted_convergence import CRITERIA

    r = runners(days=0.25)["L_control", "north"]
    zero = endpoint(reference.out / "initial_north.nc")
    ref = tmp_path / "numerical_verification" / key
    r.month(1, zero, None, None, ref, completed_states=True)
    physical_audit = audit_case(
        ROOT,
        ref,
        "L_control",
        "north",
        1,
        r.item,
        r.forcing_provider,
        zero,
        days=0.25,
        months=MONTHS,
        configuration_path=b_case.CONFIG,
        frozen={**reference.identity["code"], b_case.CONFIG: b_case.CONFIG_SHA},
        completed_states=True,
    )
    ah.atomic_json(ref / "independent_physical_audit.json", physical_audit)
    prefix = tmp_path / "half_quarter_L_control_north_2008-02"
    rows = []
    budgets = []
    with (
        xr.open_dataset(folder / "states.nc") as a,
        xr.open_dataset(ref / "states.nc") as b,
    ):
        for i in range(1, 59):
            t = i * 43200
            rows.extend(
                comparison(
                    a.temperature_anomaly.values[i : i + 1],
                    b.temperature_anomaly.values[2 * i : 2 * i + 1],
                    r.data,
                    {"full_active": r.data["active"]},
                    [t],
                    CRITERIA,
                )
            )
            budgets.append(
                dict(
                    time_seconds=t,
                    left_process_J=cumulative(folder, t),
                    right_process_J=cumulative(ref, t),
                )
            )
    assert all(x["passed"] for x in rows)
    result = dict(
        hemisphere=r.h,
        all_passed=True,
        failures=[],
        rows=rows,
        left_sha256=checksum(folder / "states.nc"),
        right_sha256=checksum(ref / "states.nc"),
    )
    ah.atomic_json(prefix.with_suffix(".json"), result)
    physical = tmp_path / (prefix.name + "_physical.json")
    ah.atomic_json(physical, {"rows": budgets})
    _, deps, verification = contract(key, proof)
    assert deps == {"initial_north.nc"} and len(verification) == 17
    physical.unlink()
    with pytest.raises(FileNotFoundError):
        contract(key, proof)


def test_admission_and_clock(tmp_path):
    r = runners()["L0", "north"]
    for i in (0, -1, 3):
        with pytest.raises(ValueError):
            r.month(i, None, None, None, tmp_path / "forbidden")
        with pytest.raises(ValueError):
            r.prescribed_source_provider(i)
    r.forcing_provider.pcs[1, 0] += 1
    with pytest.raises(ValueError, match="inputs"):
        r.effective_case()
    r = runners()["L0", "north"]
    r.s.additional_rate = np.roll(r.s.additional_rate, 1, axis=1)
    with pytest.raises(ValueError):
        r.effective_case()
    assert not (tmp_path / "forbidden").exists()


def test_depth_membership(reference, tmp_path):
    contract = monthly_contract(tmp_path, tmp_path, MONTHS, [], depth_case=True)
    for i in (0, 1, 5):
        key = ORDER[i]
        folder = tmp_path / key
        shutil.copytree(reference.out / key, folder)
        proof = folder / "independent_physical_audit.json"
        audit = read(proof)
        proof.unlink()
        files, deps, verification = contract(key, audit)
        assert (
            len(files) == 14 and len(deps) == {0: 0, 1: 1, 5: 3}[i] and not verification
        )
        (folder / "extra.json").write_text("{}")
        with pytest.raises(ValueError, match="Unexpected"):
            contract(key, audit)
