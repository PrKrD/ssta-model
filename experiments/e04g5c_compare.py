"""Reuse the frozen 5b statistics with a read-only routing of product paths."""

import sys
from unittest.mock import patch

import e04g5b_compare as prior
import e04g5b_modes as modes
import numpy as np
import xarray as xr
from e04g5c import OLD, POLICIES, ROOT, D, digest, read, save


def location(tag):
    return (D if tag[1:] in POLICIES else OLD) / tag


def folder(tag, h, m, p="L0"):
    return location(tag) / "output" / p / h / m


def verify(tag):
    root = location(tag)
    r = read(root / "result.json")
    for key, value in r["states"].items():
        assert digest(root / key) == value
    for key, value in r["reference"].items():
        assert digest((ROOT if root.parent == D else prior.REF) / key) == value
    if root.parent == D:
        trial = read(root / "trial.json")
        assert trial["method"] == tag[1:] and trial["experimental"]
        for k in ("e04g5a.py", "e04g5b.py", "e04g5c.py"):
            assert digest(ROOT / "experiments" / k) == trial["identity"]["artifacts"][k]
        assert len(r["states"]) == 4 * len(prior.months(tag))
    else:
        assert (
            digest(root / "result.json")
            == prior.read(OLD / "results.json")["evidence"][tag + "/result.json"]
        )
    return r


def identical(left, right, subset=False):
    verify(left)
    for path in verify(right)["states"]:
        with (
            xr.open_dataset(location(left) / path) as a,
            xr.open_dataset(location(right) / path) as b,
        ):
            if subset:
                a = a.sel(time=b.time)
            np.testing.assert_array_equal(a.time, b.time)
            np.testing.assert_array_equal(a.temperature_anomaly, b.temperature_anomaly)


def evaluate(left, right):
    path = D / (left + "-" + right + ".json")
    if path.exists():
        return
    verify(left)
    verify(right)
    with patch.object(prior, "folder", folder):
        v = prior.compare(left, right)
        g = prior.gate(left, right)
    save(path, dict(v, gate=g))
    print(
        left,
        right,
        g["dates"],
        g["count"],
        g["worst"]["p99_K"],
        g["worst"]["p99_K_where"],
        flush=True,
    )


def modal(tag):
    path = D / tag / "modes.json"
    if path.exists():
        return
    verify(tag)
    with patch.object(modes, "folder", folder):
        save(path, {h: modes.diagnose(tag, h) for h in prior.HEMS})


if __name__ == "__main__":
    for pair in sys.argv[1:]:
        if "-" in pair:
            evaluate(*pair.split("-"))
        elif "=" in pair:
            identical(*pair.split("="), subset=True)
        else:
            modal(pair)
