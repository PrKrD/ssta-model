import hashlib
from io import BytesIO
from unittest.mock import Mock
from urllib.error import HTTPError

import numpy as np
import pytest
import xarray as xr

from ssta_model.data import ecco_acquisition as acq


def test_only_login_gets_auth(monkeypatch):
    creds = Mock(return_value=Mock(hosts={acq.URS: ("synthetic", None, "test")}))
    monkeypatch.setattr(acq.netrc, "netrc", creds)
    for host in (acq.ARCHIVE, acq.CMR, "deotb6e7tfubr.cloudfront.net"):
        assert not acq.request("https://" + host).has_header("Authorization")
    for url in (
        "http://" + acq.URS,
        "https://" + acq.URS + ".example.org",
        "https://example.org",
    ):
        with pytest.raises(acq.Stop):
            acq.request(url)
    creds.assert_not_called()
    session = Mock()
    session.open.side_effect = [
        HTTPError("", 302, "", {"Location": "https://" + acq.ARCHIVE}, BytesIO()),
        BytesIO(),
    ]
    acq.response(session, "https://" + acq.URS)
    first, second = session.open.call_args_list
    assert first.args[0].has_header("Authorization")
    assert not second.args[0].has_header("Authorization")


def test_budget_interrupted_attempt_and_retry():
    assert acq.budget([{"reserve": 30}, {"release": 12}, {"reserve": 30}]) == 48
    acq.guard(0, 100, 0, acq.FLOOR + 100_000_000)
    for args in [
        (acq.LIMIT, 100, 0, 3 * acq.FLOOR),
        (0, 100, acq.LIMIT, 3 * acq.FLOOR),
        (0, 100, 0, acq.FLOOR),
    ]:
        with pytest.raises(acq.Stop):
            acq.guard(*args)


def test_integrity_calendar_and_coordinate_guards(tmp_path):
    p = tmp_path / "test.part"
    ds = xr.Dataset(
        {"THETA": (("time", "i"), [[1.0, 2.0]])},
        coords={
            "i": [0, 1],
            "time": np.array(["2008-02-15T12:00"], dtype="datetime64[ns]"),
            "time_bnds": (
                ("time", "nv"),
                np.array([["2008-02-01", "2008-03-01"]], dtype="datetime64[ns]"),
            ),
        },
    )
    ds.to_netcdf(p)
    row = dict(
        name="temp_2008-02_native",
        bytes=p.stat().st_size,
        reuse_sha256=None,
        checksum={
            "Algorithm": "SHA-512",
            "Value": hashlib.sha512(p.read_bytes()).hexdigest(),
        },
    )
    assert (
        acq.verify(p, row, ds)["sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()
    )
    with pytest.raises(acq.Stop, match="coordinate"):
        acq.verify(p, row, ds.assign_coords(i=[1, 0]))
    with pytest.raises(acq.Stop, match="schema"):
        acq.verify(p, row, ds.drop_vars("THETA"))
    with pytest.raises(acq.Stop, match="bounds"):
        acq.verify(p, dict(row, name="temp_2008-03_native"), ds)
    with pytest.raises(acq.Stop, match="size"):
        acq.verify(p, dict(row, bytes=1), ds)
    row["checksum"]["Value"] = "wrong"
    with pytest.raises(acq.Stop, match="SHA-512"):
        acq.verify(p, row, ds)


def test_snapshot_exact_boundary():
    ds = xr.Dataset(coords={"time": np.array(["2013-02-01"], dtype="datetime64[ns]")})
    acq.check_time(ds, "ssh_2013-02-01T000000_native")
    with pytest.raises(acq.Stop, match="timestamp"):
        acq.check_time(ds, "ssh_2013-01-01T000000_native")


def test_restart_reuses_verified_file_and_refuses_conflict(tmp_path, monkeypatch):
    import json

    raw = tmp_path / "raw"
    raw.mkdir()
    out = tmp_path / "audit"
    pilot = raw / "GRID_GEOMETRY_reference.nc"
    xr.Dataset({"x": ("i", [1.0, 2.0])}).to_netcdf(pilot)
    body = pilot.read_bytes()
    common = dict(
        bytes=len(body),
        checksum={"Algorithm": "SHA-512", "Value": hashlib.sha512(body).hexdigest()},
        revision=1,
    )
    rows = [
        dict(
            common,
            id="first",
            name=pilot.stem,
            reuse_sha256=hashlib.sha256(body).hexdigest(),
        ),
        dict(
            common,
            id="second",
            name="GRID_GEOMETRY_test",
            reuse_sha256=None,
            url="https://" + acq.ARCHIVE + "/test",
        ),
    ]
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"collections": {"geometry": {"granules": rows}}}))
    for key, value in dict(
        PLAN=plan, PIN=hashlib.sha256(plan.read_bytes()).hexdigest(), RAW=raw, OUT=out
    ).items():
        monkeypatch.setattr(acq, key, value)
    monkeypatch.setattr(acq.shutil, "disk_usage", lambda _: Mock(free=3 * acq.FLOOR))
    calls = []

    def fake(session, url):
        if url.startswith("https://" + acq.CMR):
            data = json.dumps(
                {
                    "items": [
                        {"meta": {"concept-id": r["id"], "revision-id": 1}}
                        for r in rows
                    ]
                }
            ).encode()
        else:
            calls.append(url)
            data = body
        resp = BytesIO(data)
        resp.status = 200
        resp.headers = {}
        return resp

    monkeypatch.setattr(acq, "response", fake)
    acq.run(verify_only=True)
    assert not calls
    acq.run()
    acq.run()
    dest = raw / "GRID_GEOMETRY_test.nc"
    assert dest.read_bytes() == body
    dest.write_bytes(b"conflict")
    acq.run()
    assert len(calls) == 1 and dest.read_bytes() == b"conflict"
    assert (
        json.loads((out / "journal.jsonl").read_text().splitlines()[-1])["stop"]
        == "file size or path conflict"
    )
