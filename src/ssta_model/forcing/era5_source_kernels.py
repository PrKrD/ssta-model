"""Original pressure and flux-preparation kernels, without a sibling import.

Ported from the exact Globetest sources identified in the M04 record.
Only formatting and removal of unused producer infrastructure differ.
"""

import numpy as np
import xarray as xr


def pressure_hpa(field: xr.DataArray) -> xr.DataArray:
    units = str(field.attrs.get("units", "")).strip().lower()
    if units in {"pa", "pascal", "pascals"}:
        result = field.astype(np.float64) / 100.0
    elif units in {"hpa", "hectopascal", "hectopascals", "mbar", "millibar"}:
        result = field.copy(deep=False)
    else:
        raise ValueError(f"Unsupported or absent MSLP units: {units!r}")
    result.attrs = {**field.attrs, "units": "hPa"}
    return result


def validate_months(time: xr.DataArray) -> None:
    try:
        years, months = time.dt.year.values, time.dt.month.values
        ids = years.astype(int) * 12 + months.astype(int) - 1
    except (AttributeError, ValueError, TypeError) as exc:
        raise ValueError("Time must contain decoded, finite calendar dates") from exc
    if len(ids) < 24 or not np.all(np.diff(ids) == 1):
        raise ValueError(
            "Require at least 24 consecutive monthly samples; missing, repeated, "
            "or irregular months are not filled or dropped"
        )
    if set(months.tolist()) != set(range(1, 13)):
        raise ValueError("All twelve calendar months are required")


def validate_grid(field: xr.DataArray, resolution: float | None = None) -> None:
    for name in ("latitude", "longitude"):
        declared_units = str(field[name].attrs.get("units", "")).lower()
        accepted = (
            {"degrees_north", "degree_north", "degrees_n", "degree_n", "degrees"}
            if name == "latitude"
            else {"degrees_east", "degree_east", "degrees_e", "degree_e", "degrees"}
        )
        if declared_units and declared_units not in accepted:
            raise ValueError(
                f"Unsupported {name} units: {declared_units!r}; require degrees"
            )
        c = np.asarray(field[name].values, dtype=float)
        if c.ndim != 1 or len(c) < 2 or not np.all(np.isfinite(c)):
            raise ValueError(f"Invalid {name} coordinate")
        delta = np.diff(c)
        if not np.all(delta > 0) or not np.allclose(delta, delta[0], atol=1e-7):
            raise ValueError(f"Require a regular, unique {name} grid")
        if resolution is not None and not np.allclose(delta, resolution, atol=1e-7):
            raise ValueError(
                f"Primary analysis requires native {resolution} degree {name}"
            )
    lon = field.longitude.values
    if not np.isclose(lon[-1] - lon[0] + np.diff(lon)[0], 360):
        raise ValueError(
            "Longitude must cover exactly one globe without a duplicate endpoint"
        )
    if field.latitude.min() < -90 or field.latitude.max() > 90:
        raise ValueError("Latitude outside [-90, 90]")


def select_domain(field: xr.DataArray, hemisphere: str) -> xr.DataArray:
    if hemisphere not in {"north", "south"}:
        raise ValueError("Hemisphere must be north or south")
    bounds = (20, 90) if hemisphere == "north" else (-90, -20)
    return field.where(
        (field.latitude >= bounds[0]) & (field.latitude <= bounds[1]), drop=True
    ).sortby("latitude")


def latitude_weights(latitude: np.ndarray) -> np.ndarray:
    cosine = np.cos(np.deg2rad(np.asarray(latitude, dtype=float)))
    # Exact pole has zero measure, rather than a floating point 6e-17 weight.
    cosine[np.abs(cosine) < 1e-14] = 0.0
    return np.sqrt(np.clip(cosine, 0, 1))


def monthly_anomalies(
    values: np.ndarray, months: np.ndarray, detrend: bool = False
) -> tuple[np.ndarray, np.ndarray]:
    """Independent period climatology; finite, float64 input required everywhere."""
    x = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(x)):
        raise ValueError(
            "Missing/nonfinite MSLP: no imputation or changing spatial mask allowed"
        )
    climatology = np.stack([x[months == m].mean(axis=0) for m in range(1, 13)])
    anomaly = x - climatology[months - 1]
    if detrend:
        # Residualise time against the same monthly indicators before fitting.
        # Sequential deseasonalising then ordinary detrending reintroduces a
        # seasonal cycle because raw time has different means in each month.
        t = np.arange(len(x), dtype=float)
        monthly_time = np.array([t[months == m].mean() for m in range(1, 13)])
        t -= monthly_time[months - 1]
        slope = np.tensordot(t, anomaly, axes=(0, 0)) / np.dot(t, t)
        anomaly -= t.reshape((-1,) + (1,) * (x.ndim - 1)) * slope
    return anomaly, climatology


SPECS = {
    "latent": (235034, 147, ("avg_slhtf", "mslhf"), "slhf", "W m-2"),
    "sensible": (235033, 146, ("avg_ishf", "msshf"), "sshf", "W m-2"),
    "eastward_stress": (235041, 180, ("avg_iews", "metss"), "ewss", "N m-2"),
    "northward_stress": (235042, 181, ("avg_inss", "mntss"), "nsss", "N m-2"),
}

RADIATION_SPECS = {
    "shortwave": (235037, 176, ("avg_snswrf", "msnswrf"), "ssr", "W m-2"),
    "longwave": (235038, 177, ("avg_snlwrf", "msnlwrf"), "str", "W m-2"),
}


def rate_factor(field: xr.DataArray, kind: str, dataset_attrs: dict) -> float:
    """Validate identity AND units; never infer interval from month length."""
    rate_id, accumulated_id, aliases, accumulated_name, target_units = {
        **SPECS,
        **RADIATION_SPECS,
    }[kind]
    name = str(field.name)
    param = field.attrs.get("GRIB_paramId")
    if param is not None:
        param = int(param)
        if param not in (rate_id, accumulated_id):
            raise ValueError(f"{kind}: wrong GRIB parameter {param} ({name})")
        accumulated = param == accumulated_id
    else:
        if name not in (*aliases, accumulated_name):
            raise ValueError(f"{kind}: cannot establish parameter identity for {name}")
        accumulated = name == accumulated_name
    units = (
        str(field.attrs.get("units", ""))
        .lower()
        .replace("**", "")
        .replace("^", "")
        .replace(" ", "")
    )
    rate_units = {"wm-2", "w/m2"} if target_units == "W m-2" else {"nm-2", "n/m2", "pa"}
    acc_units = (
        {"jm-2", "j/m2"} if target_units == "W m-2" else {"nm-2s", "nsm-2", "n/m2s"}
    )
    if not accumulated and units in rate_units:
        return 1.0
    if accumulated and units in acc_units:
        history = str(dataset_attrs.get("history", "")).lower()
        stream = str(
            field.attrs.get("GRIB_stream", dataset_attrs.get("GRIB_stream", ""))
        ).lower()
        if stream in ("moda", "edmo") or any(
            f'"{s}"' in history for s in ("moda", "edmo")
        ):
            return 1 / 86400
        raise ValueError(
            "Accumulated flux needs verified moda/edmo daily-mean provenance"
        )
    raise ValueError(
        f"{kind}: units {field.attrs.get('units')!r} inconsistent with parameter {param}"
    )
