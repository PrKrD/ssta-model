"""Calendar and execution boundaries, independent of external forcing installation."""

from pathlib import Path

import numpy as np
import pytest

from ssta_model import prospective
from ssta_model.archive import Collection
from ssta_model.data.annual24 import AnnualForcing, historical_months
from ssta_model.execution import Model
from tests import test_e04g6c

portable = test_e04g6c.portable


@pytest.mark.parametrize(
    "start,end",
    [
        ("1978-12", "1979-02"),
        ("2026-10", "2026-11"),
        ("2010-03", "2010-02"),
        ("1979-1", "1980-12"),
        ("2000-02-01", "2000-03"),
        ("2000-13", "2001-01"),
        (None, "2001-01"),
    ],
)
def test_bad_dates(start, end, tmp_path):
    with pytest.raises(ValueError):
        Model(tmp_path / "bad", start=start, end=end)
    assert not (tmp_path / "bad").exists()


def test_full_signed_calendar():
    months = historical_months("1979-01", "2026-10")
    assert len(months) == 575 and months[0] == "1978-12" and months[-1] == "2026-10"
    plan = prospective.resolve(Path.cwd(), "native", period=("1999-12", "2000-02"))
    assert plan.record()["bounds"] == ["1999-12-01T00:00:00", "2000-03-01T00:00:00"]
    assert len(plan.order) == 12 and plan.case("B0", "north").initial.endswith(
        "1999-12-01"
    )
    assert (
        np.diff(np.asarray(plan.record()["bounds"], dtype="datetime64[h]"))
        .astype(int)
        .item()
        == 91 * 24
    )
    assert historical_months("2026-10", "2026-10") == ("2026-09", "2026-10")


def test_forcing_never_reads_anchor():
    a = np.zeros((24, 1, 1))
    a[0] = 1
    f = AnnualForcing(np.arange(72.0).reshape(3, 24), a, -a, {}, first_index=1)
    for bad in (0, -1, True, 4):
        with pytest.raises(ValueError):
            f(bad)
    for i in range(1, 4):
        x, y = f(i)
        assert x.item() == 24 * (i - 1) == -y.item()


def test_owned_geometry_and_partial_failure(portable, tmp_path, monkeypatch):
    r = portable("r")
    g = r.geometry("north")
    g["active"].fill(False)
    assert r.geometry("north")["active"].any()
    r.identity["policy"].clear()
    assert r.identity["policy"]["hours"] == 12
    c = Collection.create(tmp_path / "obs", r)
    with pytest.raises(ValueError, match="complete"):
        c.verify(require_complete=True)

    def interrupt(*args, **kw):
        raise OSError("cut")

    monkeypatch.setattr(r, "month", interrupt)
    with pytest.raises(OSError):
        c.append(r)
    assert Collection(c.path, c.pin).end == 0
    assert not list(c.path.glob("batch-*"))


def test_clock_and_means(portable, tmp_path):
    r = portable("r", backend="C")
    assert r.time == np.datetime64("2008-02-01")
    rows, means = r.month_means()
    assert r.time == np.datetime64("2008-03-01")
    s = portable("s", backend="C")
    samples = []
    s.month(
        observe=lambda p, h, j, x: samples.append(x)
        if (p, h) == ("B0", "north")
        else None
    )
    assert len(samples) == 58 and rows["B0/north"]["solves"] == 58
    np.testing.assert_array_equal(means["B0/north"], np.mean(samples, axis=0))
    a = portable("a", service="interactive")
    a.advance()
    assert a.time == np.datetime64("2008-02-01T12") and not a.at_boundary
    with pytest.raises(ValueError):
        Collection.create(tmp_path / "partial", a, profile="visual")


def test_truncated_collection_and_wrong_restart(portable, tmp_path):
    a = portable("a")
    c = Collection.create(tmp_path / "obs", a)
    c.append(a)
    p = tmp_path / "obs/batch-00000000/north.nc"
    from ssta_model.file_identity import digest

    with pytest.raises(ValueError, match="checkpoint"):
        portable("wrong", restart=(p, digest(p)))
    c.append(a)
    assert c.verify(require_complete=True) == c.pin
    (c.blocks[0]).rename(tmp_path / "lost")
    with pytest.raises(ValueError):
        Collection(c.path, c.pin)
