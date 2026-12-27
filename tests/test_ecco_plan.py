import json
from pathlib import Path

import pytest

from ssta_model.analysis.ecco_plan import select


def test_frozen_plan():
    plan = json.loads(Path("docs/v04q1_inventory.json").read_text())
    rows = [r for c in plan["collections"].values() for r in c["granules"]]
    assert not plan["authorized_download"]
    assert len(rows) == len({r["id"] for r in rows}) == 363
    new = [r for r in rows if not r["reuse_sha256"]]
    assert len(new) == 354
    assert sum(r["bytes"] for r in new) == 8438430408
    assert all(r["checksum"]["Algorithm"] == "SHA-512" for r in new)
    for k, c in plan["collections"].items():
        if "SNAPSHOT" in k:
            assert len(c["granules"]) == 61
            assert "2013-02-01T000000" in c["granules"][-1]["name"]


def test_missing_or_duplicate_catalogue():
    key = "SSH_SNAPSHOT"
    pilot = [
        dict(collection=key, name="snap_2008-02", local_verification={"sha256": "test"})
    ]
    with pytest.raises(ValueError, match="coverage"):
        select(pilot, {key: []})
    with pytest.raises(ValueError, match="Duplicate"):
        select(pilot, {key: [{"umm": {"GranuleUR": "x"}}] * 2})


def test_moving_volume_and_leap_month_anomaly_identity():
    # Synthetic February pairs: noncyclic endpoint sampling and changing depth.
    import numpy as np

    days = np.array([29.0, 28.0, 28.0])
    h0, h1 = np.array([10.0, 11.0, 12.0]), np.array([11.0, 10.0, 13.0])
    t0, t1 = np.array([4.0, 3.0, 5.0]), np.array([6.0, 4.0, 4.0])
    heat = (h1 * t1 - h0 * t0) * 2 / (h1 + h0)
    volume = -(t0 + t1) * (h1 - h0) / (h1 + h0)
    inc = np.stack([heat, volume])
    rate = inc.sum(axis=1) / days.sum()
    anomalies = inc - rate[:, None] * days
    b0, b1 = 3.5, t1.mean()
    correction = days * rate.sum() - (b1 - b0)
    x, y = t0 - b0, t1 - b1
    total = anomalies.sum(axis=0) + correction
    np.testing.assert_allclose(total, y - x)
    np.testing.assert_allclose((x + y) * total / 2, (y * y - x * x) / 2)
