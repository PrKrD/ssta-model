"""Annual qualification boundaries without external science data."""

import json
import sys
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from ssta_model import headless, prospective, representative
from ssta_model.verify_history import inspect


def test_bounded_calendars():
    months = representative.calendar(True)
    assert months[:3] == representative.calendar(False)
    assert months[0] == "2008-01" and months[-1] == "2009-01"
    order = prospective.schedule(months)
    assert len(order) == 48
    assert order[23].endswith("/2008-07") and order[24].endswith("/2008-08")
    assert order[44].endswith("/2009-01")
    edges = np.arange("2008-02", "2009-03", dtype="datetime64[M]").astype(
        "datetime64[D]"
    )
    assert np.diff(edges).astype(int).tolist() == [
        29,
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
        31,
    ]
    assert (edges[-1] - edges[0]).astype(int) * 2 == 732


@pytest.mark.parametrize("i", [0, 13, 60])
def test_annual_limits(i):
    donor = representative.ZeroIncoming(np.ones((1, 1), bool), annual=True)
    assert next(iter(donor(12).values())).item() == 0
    with pytest.raises(ValueError, match="Outside"):
        donor(i)
    for days in (0.25, 0.5):
        with pytest.raises(ValueError, match="Outside"):
            representative.BoundedMonth.month(
                SimpleNamespace(days=days, annual=True), i
            )


@pytest.mark.parametrize("mode", ["e03d", "e04f"])
def test_no_arbitrary_interval(tmp_path, monkeypatch, mode):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "headless",
            mode,
            "--backend",
            "numpy",
            "--output",
            str(tmp_path),
            "--months",
            "13",
        ],
    )
    with pytest.raises(SystemExit):
        headless.main()
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("fault", ["portable", "gamma", "calendar", "order"])
def test_admission_before_output(tmp_path, fault):
    plan = prospective.resolve(headless.ROOT, "numpy")
    bad = {
        "portable": True,
        "calendar": plan.months[:13],
        "order": plan.order[:48],
        "gamma": (replace(plan.cases[0], gamma=16), *plan.cases[1:]),
    }
    key = {"calendar": "months", "gamma": "cases"}.get(fault, fault)
    with pytest.raises(ValueError, match="authenticated"):
        headless.qualify_annual(
            tmp_path,
            SimpleNamespace(
                root=headless.ROOT, plan=replace(plan, **{key: bad[fault]})
            ),
        )
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("fault", ["bounds", "verification", "version", "order"])
def test_inspector_rejects_wrong_scope(tmp_path, fault):
    out = tmp_path / "output"
    out.mkdir()
    (out / "writer.lock").touch()
    plan = prospective.resolve(headless.ROOT, "numpy")
    q = dict(
        bounds=["2008-02-01", "2009-02-01"],
        verification=["B0/north/2008-02", "B0/south/2008-02"],
        order=list(prospective.schedule(representative.calendar(True))),
    )
    if fault == "bounds":
        q["bounds"][1] = "2009-03-01"
    elif fault != "version":
        q[fault].pop()
    record = dict(
        experiment="E04f",
        journal_version=2 if fault == "version" else 3,
        member=plan.member,
        execution=dict(request=plan.record()),
        qualification=q,
    )
    (out / "inputs.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="annual|schedule"):
        inspect(tmp_path)
