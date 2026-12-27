"""Sequential, frozen Q2a transfer. Never log exception strings or request URLs."""

import base64
import fcntl
import hashlib
import http.client
import json
import netrc
import os
import re
import shutil
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode, urljoin, urlsplit

import numpy as np
import xarray as xr

PLAN = Path("docs/v04q1_inventory.json")
PIN = "b0aa1645eeddf7be106d20b8a33c388bf06b06680b0722a91788cc6b2decb47f"
RAW = Path("data/raw/ecco")
OUT = Path("runs/scientific_analysis/v04q2a")
URS = "urs.earthdata.nasa.gov"
ARCHIVE = "archive.podaac.earthdata.nasa.gov"
CMR = "cmr.earthdata.nasa.gov"
LIMIT = 10_000_000_000
FLOOR = 20_000_000_000
PILOT = "OCEAN_3D_TEMPERATURE_FLUX_mon_mean_2008-03_ECCO_V4r4_native_llc0090"


class Stop(Exception):
    """Only literal, non-sensitive reasons."""


class Manual(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args):
        return None


def request(url):
    u = urlsplit(url)
    if (
        u.scheme != "https"
        or u.netloc not in {URS, ARCHIVE, CMR, "deotb6e7tfubr.cloudfront.net"}
        and not re.fullmatch(r"[a-z0-9.-]+\.amazonaws\.com", u.netloc)
    ):
        raise Stop("redirect rejected")
    req = urllib.request.Request(url)
    if u.netloc == URS:
        auth = netrc.netrc().hosts.get(URS)
        if not auth:
            raise Stop("Earthdata login unavailable")
        token = base64.b64encode(f"{auth[0]}:{auth[2]}".encode()).decode()
        req.add_unredirected_header("Authorization", "Basic " + token)
    return req


def response(session, url):
    for _ in range(10):
        try:
            return session.open(request(url), timeout=90)
        except urllib.error.HTTPError as error:
            with error:
                if error.code not in (301, 302, 303, 307, 308):
                    raise
                url = urljoin(url, error.headers["Location"])
    raise Stop("authentication redirect limit")


def check_time(ds, name):
    match = re.search(r"_(\d{4}-\d{2})(-01T000000)?_", name)
    if not match:
        if not name.startswith("GRID_GEOMETRY_"):
            raise Stop("unknown time")
        return
    month = np.datetime64(match[1], "M")
    start, end = np.array([month, month + 1]).astype("datetime64[ns]")
    if not match[2]:
        if not np.array_equal(ds.time_bnds.values.reshape(-1), [start, end]):
            raise Stop("time bounds")
        start = start + (end - start) // 2
    if not np.array_equal(ds.time.values, [start]):
        raise Stop("timestamp")


def verify(path, row, reference):
    if path.is_symlink() or path.stat().st_size != row["bytes"]:
        raise Stop("file size or path conflict")
    with path.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha512").hexdigest()
        stream.seek(0)
        local = hashlib.file_digest(stream, "sha256").hexdigest()
    if row["checksum"] and row["checksum"] != {"Algorithm": "SHA-512", "Value": sha}:
        raise Stop("SHA-512 mismatch")
    if row["reuse_sha256"] and local != row["reuse_sha256"]:
        raise Stop("pilot SHA-256 mismatch")
    with xr.open_dataset(path, engine="netcdf4") as ds:
        if ds.sizes != reference.sizes or set(ds.variables) != set(reference.variables):
            raise Stop("schema conflict")
        for key, v in reference.variables.items():
            if ds[key].dims != v.dims or ds[key].attrs.get("units") != v.attrs.get(
                "units"
            ):
                raise Stop("dimensions or units")
            if key in reference.coords and key not in ("time", "time_bnds"):
                if not np.array_equal(ds[key].values, v.values, equal_nan=True):
                    raise Stop("coordinate conflict")
        check_time(ds, row["name"])
    return dict(sha256=local, sha512=sha, allocated=path.stat().st_blocks * 512)


def guard(charged, size, used, free):
    # Leave headroom for redirects, protocol overhead and incomplete reads.
    if charged + size + 250_000_000 > LIMIT:
        raise Stop("network limit")
    if used + size + 10_000_000 > LIMIT or free - size - 10_000_000 < FLOOR:
        raise Stop("disk limit")


def budget(events):
    # A killed process leaves an outstanding full reservation, never a free retry.
    return sum(e.get("reserve", 0) - e.get("release", 0) for e in events)


def run(*, verify_only=False):
    data = PLAN.read_bytes()
    if hashlib.sha256(data).hexdigest() != PIN:
        raise Stop("inventory changed")
    groups = json.loads(data)["collections"]
    rows = [r for c in groups.values() for r in c["granules"]]
    refs = {
        r["id"]: next(x for x in c["granules"] if x["reuse_sha256"])
        for c in groups.values()
        for r in c["granules"]
    }
    rows.sort(key=lambda r: 0 if r["reuse_sha256"] else 1 if r["name"] == PILOT else 2)
    OUT.mkdir(parents=True, exist_ok=True)
    journal = (OUT / "journal.jsonl").open("a+")
    fcntl.flock(journal, fcntl.LOCK_EX | fcntl.LOCK_NB)
    journal.seek(0)
    events = [json.loads(line) for line in journal]
    if events and events[0].get("pin") != PIN:
        raise Stop("journal inventory conflict")

    def log(**event):
        event["utc"] = datetime.now(timezone.utc).isoformat()
        journal.write(json.dumps(event) + "\n")
        journal.flush()
        os.fsync(journal.fileno())
        events.append(event)

    def path(r):
        return RAW / (r["name"] + ".nc")

    def allocated():
        return sum(
            p.stat().st_blocks * 512
            for p in [*RAW.glob("*.nc"), *OUT.iterdir()]
            if p.is_file()
        )

    if not events:
        log(pin=PIN, baseline=allocated(), free=shutil.disk_usage(RAW).free)
    session = urllib.request.build_opener(
        Manual(), urllib.request.HTTPCookieProcessor()
    )

    def fetch(url, key, size, target=None):
        for attempt in range(3):
            guard(
                budget(events),
                size,
                allocated() - events[0]["baseline"],
                shutil.disk_usage(RAW).free,
            )
            log(reserve=size, key=key)
            start = time.monotonic()
            count = 0
            status = None
            result = bytearray()
            try:
                with response(session, url) as resp:
                    status = resp.status
                    if status != 200:
                        raise Stop("HTTP status")
                    if target and "text/html" in resp.headers.get("Content-Type", ""):
                        raise Stop("login page")
                    if target and resp.headers.get("Content-Length") not in (
                        None,
                        str(size),
                    ):
                        raise Stop("HTTP size")
                    while chunk := resp.read(min(262144, size - count + 1)):
                        count += len(chunk)
                        if count > size:
                            raise Stop("oversize response")
                        if target:
                            target.write(chunk)
                        else:
                            result.extend(chunk)
                    if target and count != size:
                        raise Stop("short response")
                    return result
            except (
                urllib.error.URLError,
                TimeoutError,
                ConnectionError,
                http.client.HTTPException,
            ) as exc:
                status = getattr(exc, "code", status)
                if isinstance(exc, urllib.error.HTTPError) and status not in (
                    408,
                    429,
                    500,
                    502,
                    503,
                    504,
                ):
                    raise Stop(f"HTTP {status}") from None
                if attempt == 2:
                    raise Stop("network retries exhausted") from None
                if target:
                    target.seek(0)
                    target.truncate()
            finally:
                log(
                    key=key,
                    status=status,
                    received=count,
                    release=size - count,
                    seconds=time.monotonic() - start,
                )
            time.sleep(2**attempt)

    checked = {}
    reason = None
    started = time.monotonic()
    try:
        for i, r in enumerate(rows):
            p = path(r)
            if i % 30 == 0:
                batch = rows[i : i + 30]
                query = urlencode(
                    {"concept_id[]": [x["id"] for x in batch], "page_size": 30},
                    doseq=True,
                )
                payload = json.loads(
                    fetch(
                        "https://" + CMR + "/search/granules.umm_json?" + query,
                        "CMR",
                        2_000_000,
                    )
                )
                current = {
                    x["meta"]["concept-id"]: x["meta"]["revision-id"]
                    for x in payload["items"]
                }
                if current != {x["id"]: x["revision"] for x in batch}:
                    raise Stop("CMR revision or identity conflict")
            if p.is_symlink() or (r["reuse_sha256"] and not p.exists()):
                raise Stop("existing input conflict")
            tmp = OUT / (p.name + ".part")
            new = not p.exists()
            if new:
                if verify_only:
                    raise Stop("required file missing")
                if tmp.is_symlink():
                    raise Stop("partial path conflict")
                if tmp.exists():
                    tmp = OUT / (p.name + f".{len(events)}.part")
                with tmp.open("xb") as stream:
                    fetch(r["url"], r["id"], r["bytes"], stream)
                    stream.flush()
                    os.fsync(stream.fileno())
            with xr.open_dataset(path(refs[r["id"]])) as ref:
                info = verify(tmp if new else p, r, ref)
            if new:
                os.link(tmp, p)
                tmp.unlink()
            checked[r["id"]] = info
            log(verified=r["id"], installed=new, **info)
            if i in (8, 9) or (i + 1) % 10 == 0:
                print("Verified", i + 1, flush=True)
    except Exception as exc:
        reason = str(exc) if isinstance(exc, Stop) else type(exc).__name__
        print("Stopped:", reason, "after", len(checked), flush=True)
    finally:
        log(
            runtime=time.monotonic() - started, verified_count=len(checked), stop=reason
        )
        report = dict(
            pin=PIN,
            verify_only=verify_only,
            installed_ids=sorted({e["verified"] for e in events if e.get("installed")}),
            science_bytes=sum(
                e.get("received", 0) for e in events if e.get("key") != "CMR"
            ),
            metadata_bytes=sum(
                e.get("received", 0) for e in events if e.get("key") == "CMR"
            ),
            stop=reason,
            verified=len(checked),
            charged=budget(events),
            received=sum(e.get("received", 0) for e in events),
            runtime=sum(e.get("runtime", 0) for e in events),
            allocated_delta=allocated() - events[0]["baseline"],
            free=shutil.disk_usage(RAW).free,
            objects=[
                dict(
                    name=r["name"],
                    id=r["id"],
                    revision=r["revision"],
                    bytes=r["bytes"],
                    verification=checked.get(r["id"]),
                )
                for r in rows
            ],
        )
        with (OUT / f"receipt-{len(events)}.json").open("x") as stream:
            json.dump(report, stream, indent=2)
        journal.close()
    return len(checked) == 363
