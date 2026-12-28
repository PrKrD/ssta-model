"""Portable checks of the A13 review layer; no local run tree required."""

import importlib
from pathlib import Path

import pytest


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(Path("experiments").resolve()))
    return importlib.import_module("a13")


def test_review(review):
    review.validate(review.read(review.LEDGER), review.REPORT.read_text())
    assert review.checksum(review.REG) == review.PLAN["register"]


@pytest.mark.parametrize(
    "key,value",
    [
        ("finding", "F02"),
        ("references", ["missing"]),
        ("owner", ""),
        ("missing", ""),
        ("gate", "A14 blocker"),
        ("disposition", "corrected"),
    ],
)
def test_bad_row(review, key, value):
    data = review.read(review.LEDGER)
    data["rows"][0][key] = value
    with pytest.raises(AssertionError):
        review.validate(data, review.REPORT.read_text())


def test_bad_decision(review):
    data = review.read(review.LEDGER)
    data["ready_for_A14"] = False
    with pytest.raises(AssertionError):
        review.validate(data, review.REPORT.read_text())
