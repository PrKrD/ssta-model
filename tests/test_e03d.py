"""Bounded real execution gates without real data or a real trajectory in CI."""

import sys
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from ssta_model import headless as x
from ssta_model import prospective as p
from ssta_model import representative as real
from ssta_model.analysis.refinement import comparison, percentile
from ssta_model.monthly_audit import SOURCE_NAME


@pytest.mark.parametrize(
    "change", ["portable", "order", "months", "member", "gamma", "backend"]
)
def test_scope_rejected_before_output(tmp_path, change):
    plan = p.resolve(x.ROOT, "numpy")
    real.check_plan(SimpleNamespace(root=x.ROOT, plan=plan))
    if change in ("gamma", "backend"):
        altered = replace(
            plan.cases[1], **{change: 16 if change == "gamma" else "native"}
        )
        wrong = replace(plan, cases=(plan.cases[0], altered, *plan.cases[2:]))
    else:
        wrong = replace(
            plan,
            **{
                change: dict(
                    portable=True,
                    order=plan.order[::-1],
                    months=plan.months[:4],
                    member="other",
                )[change]
            },
        )
    with pytest.raises(ValueError, match="authenticated"):
        x.qualify(tmp_path, SimpleNamespace(root=x.ROOT, plan=wrong))
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("days,index", [(0.5, 0), (0.5, 3), (0.5, 60), (0.25, 2)])
def test_no_extra_interval(days, index):
    with pytest.raises(ValueError, match="Outside"):
        real.BoundedMonth.month(SimpleNamespace(days=days), index)


def test_no_cli_extension(monkeypatch, tmp_path):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "headless",
            "e03d",
            "--backend",
            "numpy",
            "--output",
            str(tmp_path),
            "--months",
            "3",
        ],
    )
    with pytest.raises(SystemExit) as exc:
        x.main()
    assert exc.value.code == 2
    assert not list(tmp_path.iterdir())


def test_masked_donor():
    source = real.ZeroIncoming(np.array([[True, False]]))
    assert source.enabled is False
    for i in (1, 2):
        np.testing.assert_array_equal(source(i)[SOURCE_NAME], [[0.0, np.nan]])
    with pytest.raises(ValueError):
        source(3)


def test_area_and_inclusive_gate():
    # Weight midpoints .125 and .625, so q=.375 is halfway between 0 and 2.
    assert percentile(np.array([0.0, 2.0]), np.array([1.0, 3.0]), [37.5])[0] == 1
    data = dict(area=np.array([[1.0, 3.0]]), latitude=[10.0], longitude=[0.0, 200.0])
    masks = dict(active=np.ones((1, 2), bool))

    def row(limit):
        return comparison(
            np.array([[[0.0, -2.0]]]),
            np.zeros((1, 1, 2)),
            data,
            masks,
            [43200],
            dict(rms_K=np.sqrt(3), p99_K=2, maximum_K=limit),
        )[0]

    assert row(2)["passed"] and row(2)["longitude"] == -160
    assert not row(np.nextafter(2.0, 0.0))["passed"]


def test_changed_proof(tmp_path):
    f = tmp_path / "proof.json"
    real.publish(f, {"passed": True})
    real.publish(f, {"passed": True})
    with pytest.raises(ValueError):
        real.publish(f, {"passed": False})
    assert x.read(f) == {"passed": True}


def test_reject_extra_history(tmp_path):
    h = SimpleNamespace(out=tmp_path, order=())
    for name in ("inputs.json", "initial_north.nc", "initial_south.nc", "writer.lock"):
        (tmp_path / name).touch()
    real.verify_membership(h)
    (tmp_path / "extra.nc").touch()
    with pytest.raises(ValueError):
        real.verify_membership(h)
