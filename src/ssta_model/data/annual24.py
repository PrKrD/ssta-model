"""Authenticated Annual24 pair, not a configurable reconstruction or refit."""

import numpy as np
import xarray as xr

from ssta_model.file_identity import bounded_path
from ssta_model.file_identity import digest as checksum
from ssta_model.forcing.historical import reconstruct_month

# Published V04-L source_identity_preflight.json. Runtime maps have no
# standalone hemisphere attribute; the signed pairing is part of the identity.
PAIRS = {
    "north": (
        "827bc05b08ea3cb472f0398a9201cb60d2737246bc9fd82ec118272c4350dc66",
        "8cf4272b89d27c489a5f2b01b216607f268d4d047c936238342acd282ad802bd",
    ),
    "south": (
        "05dd1667554cf834f7247780bb587e1cc629b70f2475c7bd3654aefdb8df9f11",
        "a6500aa012b8e52175fbd0da7eaadd5e262e1c636b51ab9a0755ed0a5fb894a0",
    ),
}
CALENDAR = np.datetime64("1979-01", "M") + np.arange(574)


def historical_months(start, end):
    """Inclusive signed forcing labels; index zero is a calendar marker, never a PC."""
    import re

    for value in (start, end):
        if not isinstance(value, str) or not re.fullmatch(
            r"[0-9]{4}-(0[1-9]|1[0-2])", value
        ):
            raise ValueError("Expected a month in YYYY-MM format")
    first, last = np.datetime64(start, "M"), np.datetime64(end, "M")
    if not CALENDAR[0] <= first <= last <= CALENDAR[-1]:
        raise ValueError(f"Require {CALENDAR[0]} <= start <= end <= {CALENDAR[-1]}")
    return tuple(map(str, np.arange(first - 1, last + 1, dtype="datetime64[M]")))


class AnnualForcing:
    """Fixed maps applied directly to external dimensionless PC vectors."""

    def __init__(self, pcs, turbulent, ekman, identity, *, first_index=0):
        self.first_index = first_index
        self.pcs, self.turbulent, self.ekman = pcs, turbulent, ekman
        self.identity = identity

    def sources(self, pc):
        return reconstruct_month(pc, self.turbulent), reconstruct_month(pc, self.ekman)

    def __call__(self, index):
        if (
            not isinstance(index, (int, np.integer))
            or isinstance(index, (bool, np.bool_))
            or not self.first_index <= index < len(self.pcs) + self.first_index
        ):
            raise ValueError("Invalid Annual24 index")
        return self.sources(self.pcs[index - self.first_index])


def checked_fields(scores, maps, h, months, latitude, longitude):
    labels = np.arange(1, 25)
    if (
        h not in PAIRS
        or scores.attrs.get("hemisphere") != h
        or scores.attrs.get("intercept")
        != "not applicable; monthly climatology removed; no detrending"
    ):
        raise ValueError("Annual24 hemisphere or calibration mismatch")
    pc = scores.standardized_pc
    if (
        pc.dims != ("time", "mode")
        or pc.attrs.get("units") != "1"
        or pc.attrs.get("ddof") != 1
        or not np.array_equal(scores.time.values, CALENDAR.astype("datetime64[ns]"))
    ):
        raise ValueError(
            "Annual24 score dimensions, standardization or calendar mismatch"
        )
    for d in (scores, maps):
        if not np.array_equal(d.mode.values, labels):
            raise ValueError("Annual24 mode order mismatch")
    if (
        maps.attrs.get("representation") != "annual24_intercept_free"
        or not np.array_equal(maps.latitude.values, latitude)
        or not np.array_equal(maps.longitude.values, longitude)
    ):
        raise ValueError("Annual24 grid or representation mismatch")
    for v in (maps.turbulent, maps.ekman):
        if (
            v.dims != ("mode", "latitude", "longitude")
            or v.attrs.get("units") != "W m-2 per dimensionless PC"
        ):
            raise ValueError("Annual24 response orientation or units mismatch")
    months = np.asarray(months)
    if (
        months.ndim != 1
        or not months.size
        or not np.array_equal(months, months[0] + np.arange(len(months)))
        or months[0] < CALENDAR[0]
        or months[-1] > CALENDAR[-1]
    ):
        raise ValueError("Annual24 forcing bracket mismatch")
    values = pc.values
    t, e = maps.turbulent.values, maps.ekman.values
    wet = np.isfinite(t[0])
    if (
        not wet.any()
        or not np.isfinite(values).all()
        or any(np.isinf(v).any() or not (np.isfinite(v) == wet).all() for v in (t, e))
    ):
        raise ValueError("Annual24 invalid score or map support")
    return values[np.searchsorted(CALENDAR, months)], t, e


def load_pair(root, h, basis_name, months):
    if h not in PAIRS:
        raise ValueError("Unknown Annual24 hemisphere")
    basis = bounded_path(root, basis_name)
    path = bounded_path(
        root,
        f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc",
    )
    if (
        not basis.is_file()
        or not path.is_file()
        or (checksum(basis), checksum(path)) != PAIRS[h]
    ):
        raise ValueError("Annual24 signed basis/map fingerprint mismatch")
    lat = (
        90.125 - 0.5 * np.arange(141)
        if h == "north"
        else -20.125 - 0.5 * np.arange(141)
    )
    lat = np.clip(lat, -90, 90)
    with xr.open_dataset(basis) as scores, xr.open_dataset(path) as maps:
        return checked_fields(
            scores, maps, h, months, lat, 0.125 + 0.5 * np.arange(720)
        )
