"""Portable synthesis checks; do not require local numerical products."""

import importlib
from pathlib import Path

import pytest


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(Path("experiments").resolve()))
    tools = importlib.import_module("a14_evidence")
    model = importlib.import_module("a14")
    return (
        tools,
        model.read(Path("docs/a14_index.json")),
        [x.read_text() for x in model.DOCS],
    )


def test_contract(review):
    tools, index, docs = review
    tools.validate_index(index, docs)


@pytest.mark.parametrize(
    "bad", ["operator", "owner", "clock", "variance", "genealogy", "claim"]
)
def test_corruption(review, bad):
    tools, index, docs = review
    if bad == "operator":
        docs[1] = docs[1].replace("B (thermal) full", "A (thermal) full")
    if bad == "owner":
        index["trace"][0]["owner"] = "none"
    if bad == "clock":
        docs[0] = docs[0].replace("| B0 |", "| other |")
    if bad == "variance":
        index["quantitative"]["M"]["L0"][2] = 0
    if bad == "genealogy":
        index["genealogy"].pop()
    if bad == "claim":
        index["trace"][2]["wording"] = "independent proof"
    with pytest.raises(AssertionError):
        tools.validate_index(index, docs)
