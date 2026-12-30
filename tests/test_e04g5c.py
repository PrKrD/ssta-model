"""Experimental clock ordering, endpoint alignment and heat quadrature."""

import importlib
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def screen(monkeypatch):
    monkeypatch.syspath_prepend(
        str(Path(__file__).resolve().parents[1] / "experiments")
    )
    return importlib.import_module("e04g5c")


@pytest.mark.parametrize(
    "name,widths", [("BAB", [24]), ("Q4", [4, 16, 4]), ("Q6", [6, 12, 6])]
)
def test_clocks(screen, name, widths):
    stages = screen.compose(name, "ABA", 86400, 30 * 86400)
    assert [dt / 3600 for op, dt, _ in stages if op == "A"] == widths
    for kind in "AB":
        clock = 30 * 86400
        for op, dt, t in stages:
            if op == kind:
                assert t == clock and dt > 0
                clock += dt
        assert clock == 31 * 86400
    assert [(op, dt) for op, dt, _ in stages] == [
        (op, dt) for op, dt, _ in reversed(stages)
    ]


@pytest.mark.parametrize("name", ["BAB", "Q4", "Q6"])
def test_smooth_affine_order(screen, name):
    # x'=1 during A and x'=-x during B; total exact solution 1-exp(-t).
    errors = []
    for n in (16, 32, 64):
        x = 0.0
        for _ in range(n):
            for kind, dt, _ in screen.compose(name, "ABA", 86400, 0):
                h = dt / 86400 / n
                x = x + h if kind == "A" else x * (1 - h / 2) / (1 + h / 2)
        errors.append(abs(x + np.expm1(-1)))
    assert np.allclose(np.array(errors[:-1]) / errors[1:], 4, rtol=0.01)


def test_reject_invalid(screen):
    for args in [("Q4", "ABA", 43200), ("Q6", "BAB", 86400), ("ABA", "ABA", 86400)]:
        with pytest.raises(ValueError):
            screen.compose(*args, 0)
    for tag in ["n18", "nQ5", "xQ4", "nQ4/"]:
        with pytest.raises(ValueError):
            screen.run(tag)


def test_work(screen):
    for name, north, south in [("Q4", 11, 12), ("Q6", 12, 12), ("BAB", 11, 12)]:
        widths = [
            dt for op, dt, _ in screen.compose(name, "ABA", 86400, 0) if op == "A"
        ]
        for rate, expected in [(6.037623251556213e-5, north), (6.6990729e-5, south)]:
            assert sum(np.ceil(dt * rate / 0.5) for dt in widths) == expected
