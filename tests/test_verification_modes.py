"""E02a-1: test persisted validation without running an ocean integration."""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from ssta_model import long_historical_reference as long
from ssta_model import prescribed_subsurface_experiment as prescribed
from ssta_model.accepted_history import recover_or_compute
from ssta_model.analysis.recovered_baseline import case_summary

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def case(tmp_path):
    folder = tmp_path / "candidate"
    folder.mkdir()
    records = {
        "performance": {"maximum_cell_closure_tolerance_ratio": 1},
        "budget": {"whole_step_relative_budget": 1e-8},
        "solves": [
            dict(
                rejected=False,
                cg_status=0,
                physical_maximum_W_m2=1e-6,
                physical_norm_relative_residual=1e-10,
            )
        ],
        "stages": [
            dict(
                operator="B",
                relative_budget_residual=1e-10,
                temperature_quadrature="reduced old/new average",
            )
        ],
        "advection": [
            dict(relative_budget_residual=1e-10, max_absolute_face_CFL=0.25 + 1e-12)
        ],
        "monitor": [
            dict(
                minimum_K=0,
                maximum_K=0,
                neighbour_contrast_maximum_K=0,
                gradient_rms_K_100km=0,
                high_mode_projection_K=0,
            )
        ],
    }
    for key, value in records.items():
        (folder / f"{key}.json").write_text(json.dumps(value))
    return folder


def test_inclusive_limits_and_no_advection(case):
    assert case_summary(case)["maximum_CFL"] == 0.25 + 1e-12
    (case / "advection.json").write_text("[]")
    assert case_summary(case)["maximum_CFL"] == 0


@pytest.mark.parametrize(
    "record,field,bad",
    [
        ("advection", "max_absolute_face_CFL", 0.5),
        ("advection", "max_absolute_face_CFL", float("nan")),
        ("advection", "relative_budget_residual", float("-inf")),
        ("solves", "physical_maximum_W_m2", 1.01e-6),
        ("solves", "physical_norm_relative_residual", float("inf")),
        ("solves", "cg_status", 1),
        ("solves", "rejected", True),
        ("stages", "temperature_quadrature", "old"),
        ("stages", "relative_budget_residual", 2e-10),
        ("budget", "whole_step_relative_budget", 2e-8),
        ("performance", "maximum_cell_closure_tolerance_ratio", 1.01),
    ],
)
def test_bad_candidate_is_fatal(case, record, field, bad):
    path = case / f"{record}.json"
    value = json.loads(path.read_text())
    if isinstance(value, list):
        value.append(
            {**value[0], field: bad}
        )  # NaN must not hide behind a finite maximum.
    else:
        value[field] = bad
    path.write_text(json.dumps(value))
    before = {p: p.read_bytes() for p in case.iterdir()}
    with pytest.raises(ValueError, match=field):
        recover_or_compute(
            case.parent,
            case,
            [p.name for p in before],
            case.parent / "incomplete",
            lambda _: pytest.fail("recomputed invalid case"),
            case_summary,
        )
    assert {p: p.read_bytes() for p in case.parent.rglob("*") if p.is_file()} == before


def test_missing_cfl(case):
    (case / "advection.json").write_text('[{"relative_budget_residual":0}]')
    with pytest.raises(KeyError, match="max_absolute_face_CFL"):
        case_summary(case)


@pytest.mark.parametrize(
    "field,bad,reason",
    [
        ("control", True, "phase"),
        ("configuration_sha256", "other", "digest"),
        ("index", 2, "index"),
    ],
)
def test_identity_before_state_access(case, field, bad, reason):
    execution = dict(
        configuration_sha256="expected",
        days=0.5,
        month="1979-02",
        index=1,
        control=False,
    )
    execution[field] = bad
    (case / "execution.json").write_text(json.dumps(execution))
    cell = np.ones((1, 1))
    with pytest.raises(ValueError, match=reason):
        long.audit_case(
            case.parent,
            case,
            "L0",
            "north",
            1,
            dict(data=dict(active=cell.astype(bool), area=cell, H=cell)),
            None,
            None,
            frozen={long.CONFIG: "expected"},
        )
    assert not (case.parent / "accepted").exists()


def test_initial_active_mask_and_immutable_proof(tmp_path, monkeypatch):
    state = np.array([0.0, np.nan])
    monkeypatch.setattr(long, "endpoint", lambda _: state)
    active = np.array([True, False])
    long._verify_initial(tmp_path, active)
    state[0] = 1.0
    with pytest.raises(ValueError, match="zero initial"):
        long._verify_initial(tmp_path, active)
    proof = tmp_path / "proof.json"
    long.retain_json(proof, {"passed": False})
    before = proof.read_bytes()
    with pytest.raises(ValueError, match="evidence mismatch"):
        long.retain_json(proof, {"passed": True})
    assert proof.read_bytes() == before


def test_invalid_production_preconditions(tmp_path, monkeypatch):
    assert long.config(ROOT)["numerics"]["cfl"] == 0.25
    cfg = tmp_path / long.CONFIG
    cfg.parent.mkdir()
    cfg.write_text((ROOT / long.CONFIG).read_text().replace("cfl = 0.25", "cfl = 0.5"))
    with pytest.raises(ValueError, match="cfl"):
        long.production(tmp_path)
    assert not (tmp_path / long.OUT).exists()
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        monkeypatch.setenv(key, "1")
    out = tmp_path / prescribed.DESTINATION
    out.mkdir(parents=True)
    source = out / "source_verification.json"
    source.write_text('{"mapping_conserves_allocated_heat":false}')
    with pytest.raises(ValueError, match="heat conservation"):
        prescribed.production(tmp_path)
    assert list(out.iterdir()) == [source]


@pytest.mark.parametrize(
    "flag,env_level,level", [("-O", "", 1), ("-OO", "", 2), ("", "1", 1), ("", "2", 2)]
)
@pytest.mark.parametrize(
    "args",
    [
        ["-c", "from ssta_model.analysis.recovered_baseline import case_summary"],
        ["-c", "from ssta_model.accepted_history import AcceptedHistory"],
        [str(ROOT / "experiments/run_v04l_long_reference.py"), "--help"],
        [str(ROOT / "experiments/run_v04b_prescribed_subsurface.py"), "--help"],
    ],
)
def test_optimized_entry_refused_before_io(tmp_path, flag, env_level, level, args):
    result = subprocess.run(
        [sys.executable, "-B", *([flag] if flag else []), *args],
        cwd=tmp_path,
        env={
            **os.environ,
            "PYTHONOPTIMIZE": env_level,
            "SSTA_DATA_ROOT": str(tmp_path),
            "PYTHONPATH": str(ROOT / "src"),
        },
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert result.returncode == 1
    assert (
        f"RuntimeError: ssta_model requires unoptimized Python (optimize={level})"
        in result.stderr
    )
    assert not list(tmp_path.iterdir())
