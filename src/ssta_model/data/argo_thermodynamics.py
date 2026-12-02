"""Guarded TEOS-10 potential temperature for reconstructed RG profiles."""

import numpy as np


def aligned_historical_sources(temperature, salinity):
    """Require exact raw coordinates and verified historical named dimensions."""
    for key in ["TIME", "LATITUDE", "LONGITUDE", "PRESSURE"]:
        if temperature[key].dims != salinity[key].dims or not np.array_equal(
            temperature[key].values, salinity[key].values
        ):
            raise ValueError(
                f"Incompatible source coordinate {key}; interpolation is not authorized"
            )
        for attribute in ["units", "calendar", "positive", "modulo"]:
            if temperature[key].attrs.get(attribute) != salinity[key].attrs.get(
                attribute
            ):
                raise ValueError(f"Incompatible {key} {attribute}")
    for suffix, dimensions in [
        ("MEAN", {"PRESSURE", "LATITUDE", "LONGITUDE"}),
        ("ANOMALY", {"TIME", "PRESSURE", "LATITUDE", "LONGITUDE"}),
    ]:
        t, s = (
            temperature[f"ARGO_TEMPERATURE_{suffix}"],
            salinity[f"ARGO_SALINITY_{suffix}"],
        )
        if set(t.dims) != dimensions or set(s.dims) != dimensions:
            raise ValueError("Unexpected temperature/salinity dimensions")
        if s.attrs.get("units") != "Practical Salinity Scale 78":
            raise ValueError("Practical Salinity convention not verified")
        if t.attrs.get("units") != "degree celcius (ITS-90)":
            raise ValueError("ITS-90 source temperature convention not verified")
        if "Jan 2004 - Dec 2018" not in t.attrs.get(
            "long_name", ""
        ) or "Jan 2004 - Dec 2018" not in s.attrs.get("long_name", ""):
            raise ValueError("Historical reference period not verified")
    return True


def potential_temperature(temperature, SP, pressure, longitude, latitude):
    """Float64 pt0; reject invalid SP before GSW can silently coerce it to zero.

    Inputs must be reconstructed absolute in-situ ITS-90 temperature (Celsius)
    and Practical Salinity, not anomalies. That documentary convention is an
    explicit caller assumption; numerical plausibility cannot certify it.
    """
    import gsw

    t, sp, p, lon, lat = np.broadcast_arrays(
        *[
            np.asarray(x, float)
            for x in [temperature, SP, pressure, longitude, latitude]
        ]
    )
    valid = (
        np.isfinite(t)
        & np.isfinite(sp)
        & (sp >= 0)
        & np.isfinite(p)
        & (p >= 0)
        & np.isfinite(lon)
        & np.isfinite(lat)
        & (abs(lat) <= 90)
    )
    sa = np.full(t.shape, np.nan)
    theta = np.full(t.shape, np.nan)
    sa[valid] = gsw.SA_from_SP(sp[valid], p[valid], lon[valid], lat[valid])
    convertible = valid & np.isfinite(sa) & (sa >= 0)
    theta[convertible] = gsw.pt0_from_t(sa[convertible], t[convertible], p[convertible])
    theta[~np.isfinite(theta)] = np.nan
    return theta, sa, valid


def complete_support(profile_valid, required):
    """One fixed all-level/all-time footprint mask; never renormalise a layer."""
    v = np.asarray(profile_valid, bool)
    r = np.asarray(required, bool)
    if v.shape[-2:] != r.shape:
        raise ValueError("Required thermodynamic support shape mismatch")
    per_month = np.all(v | ~r, axis=-2)
    return np.all(per_month, axis=0) if per_month.ndim > 1 else per_month
