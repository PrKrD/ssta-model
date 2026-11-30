"""Read-only verification of original ERA5 stresses; no production changes."""

import hashlib
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.eof_wind_stress import statistics
from ssta_model.paths import partner_root


def temporal_mean(values, weights=None, *, dtype=np.float64):
    """Mean original monthly stress rates; require every contributing month finite.

    No division by seconds, velocity-to-stress calculation or NaN filling.
    Weights optionally express month duration; default gives each month equal weight.
    """
    a = np.asarray(values)
    if a.ndim < 2 or not a.shape[0]:
        raise ValueError("Require a nonempty time axis and spatial dimensions")
    if weights is None:
        return np.where(np.isfinite(a).all(axis=0), a.mean(axis=0, dtype=dtype), np.nan)
    w = np.asarray(weights, dtype=float)
    if w.shape != (a.shape[0],) or not np.isfinite(w).all() or np.any(w <= 0):
        raise ValueError("Month weights must be finite, positive and match time")
    return np.where(
        np.isfinite(a).all(axis=0),
        np.tensordot(w / w.sum(), a.astype(dtype), axes=1),
        np.nan,
    )


def fingerprint(path):
    p = Path(path)
    with p.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    return {"bytes": p.stat().st_size, "sha256": sha}


def paired(a, b, ocean):
    """Global/ocean comparisons, including validity and precision agreement."""
    valid_a, valid_b = np.isfinite(a), np.isfinite(b)
    return {
        "finite_a": int(valid_a.sum()),
        "finite_b": int(valid_b.sum()),
        "a_only": int((valid_a & ~valid_b).sum()),
        "b_only": int((~valid_a & valid_b).sum()),
        "global": statistics(a, b, np.ones(a.shape, dtype=bool)),
        "ocean": statistics(a, b, ocean),
    }


def read_means(path):
    """Read spatial tiles containing all 192 months, never a global time cube."""
    fields = {}
    with xr.open_dataset(path) as ds:
        time = ds.valid_time.values.astype("datetime64[M]")
        assert np.all(np.diff(time).astype(int) == 1)
        assert time[0] == np.datetime64("2005-01") and time[-1] == np.datetime64(
            "2020-12"
        )
        assert len(time) == 192
        metadata = {
            "dimensions": dict(ds.sizes),
            "attributes": dict(ds.attrs),
            "time_first": str(ds.valid_time.values[0]),
            "time_last": str(ds.valid_time.values[-1]),
            "expver": np.unique(ds.expver.values).tolist(),
            "variables": {},
        }
        assert np.array_equal(ds.latitude.values, np.arange(90, -90.01, -0.25))
        assert np.array_equal(ds.longitude.values, np.arange(0, 360, 0.25))
        for key, var in zip(["tau_x", "tau_y"], ds.data_vars, strict=True):
            v = ds[var]
            assert v.attrs["units"] == "N m**-2"
            assert v.attrs["GRIB_paramId"] in (
                [229, 235041] if key == "tau_x" else [230, 235042]
            )
            arrays = {
                kind: np.full((721, 1440), np.nan)
                for kind in ["equal64", "equal32", "days64"]
            }
            info = {
                "attributes": dict(v.attrs),
                "dims": list(v.dims),
                "dtype": str(v.dtype),
                "missing": 0,
                "infinite": 0,
                "finite": 0,
                "min": float("inf"),
                "max": -float("inf"),
            }
            for start in range(0, 721, 181):
                ys = slice(start, min(start + 181, 721))
                for west in range(0, 1440, 360):
                    xs = slice(west, west + 360)
                    a = v.isel(latitude=ys, longitude=xs).values
                    for name, value in [
                        ("equal64", temporal_mean(a)),
                        ("equal32", temporal_mean(a, dtype=np.float32)),
                        (
                            "days64",
                            temporal_mean(a, ds.valid_time.dt.days_in_month.values),
                        ),
                    ]:
                        arrays[name][ys, xs] = value
                    finite = np.isfinite(a)
                    info["missing"] += int(np.isnan(a).sum())
                    info["infinite"] += int(np.isinf(a).sum())
                    info["finite"] += int(finite.sum())
                    if finite.any():
                        info["min"] = min(info["min"], float(a[finite].min()))
                        info["max"] = max(info["max"], float(a[finite].max()))
            metadata["variables"][var] = info
            fields[key] = arrays
            print(f"Read {path.name}: {var}", flush=True)
        return fields, metadata, ds.latitude.values, ds.longitude.values


def verify(old_source, new_source, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    original = [p for p in partner_root().iterdir() if p.is_file()]
    original += [
        Path(old_source),
        Path(new_source),
        Path("data/processed/era5_ocean_mask.nc"),
        Path(__file__).with_name("circulation.py"),
    ]
    earlier = Path(
        "/Users/keisha/Desktop/globetest/backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc"
    )
    if earlier.exists():
        original.append(earlier)
    original.append(Path(__file__))
    hashes = {str(p): fingerprint(p) for p in original}
    with xr.open_dataset("data/processed/era5_ocean_mask.nc") as ds:
        ocean = ds.ocean.values == 1
        land_fraction = ds.land_fraction.values
        latitude, longitude = ds.latitude.values, ds.longitude.values
    report = {"input_fingerprints": hashes, "sources": {}, "means": {}, "ekman": {}}
    recovered = {}
    for name, source, archive, pumping in [
        ("old", old_source, "mean_wind_stress", "ekman_pumping_ocean"),
        ("new", new_source, "mean_wind_stress_new", "ekman_pumping_new"),
    ]:
        fields, meta, lat, lon = read_means(Path(source))
        assert np.array_equal(lat, latitude) and np.array_equal(lon, longitude)
        with np.load(partner_root() / f"{archive}.npz", allow_pickle=False) as d:
            assert np.array_equal(d["latitude"], lat) and np.array_equal(
                d["longitude"], lon
            )
            report["means"][name] = {
                key: {
                    kind: paired(value, d[key], ocean)
                    for kind, value in candidates.items()
                }
                for key, candidates in fields.items()
            }
        report["sources"][name] = meta
        recovered[name] = {k: a["equal64"] for k, a in fields.items()}
        _, _, strict = ekman_pumping(
            recovered[name]["tau_x"],
            recovered[name]["tau_y"],
            lat,
            lon,
            ocean=land_fraction < 0.05,
        )
        _, _, reference = ekman_pumping(
            recovered[name]["tau_x"], recovered[name]["tau_y"], lat, lon, ocean=ocean
        )
        with np.load(partner_root() / f"{pumping}.npz", allow_pickle=False) as d:
            assert np.array_equal(d["latitude"], lat) and np.array_equal(
                d["longitude"], lon
            )
            report["ekman"][name] = {
                "strict_vs_archive": paired(strict, d["w_Ek"], ocean),
                "reference_vs_strict": paired(reference, strict, ocean),
                "annual_vs_archive": paired(
                    strict * 31557600, d["w_Ek_m_per_year"], ocean
                ),
            }
        np.savez_compressed(
            output / f"{name}_reconstruction.npz",
            latitude=lat,
            longitude=lon,
            tau_x=recovered[name]["tau_x"],
            tau_y=recovered[name]["tau_y"],
            tau_x_day_weighted=fields["tau_x"]["days64"],
            tau_y_day_weighted=fields["tau_y"]["days64"],
            w_strict=strict,
            w_reference=reference,
        )
    report["source_difference_vs_archive_difference"] = {}
    report["source_differences"] = {
        key: paired(recovered["new"][key], recovered["old"][key], ocean)
        for key in ["tau_x", "tau_y"]
    }
    with (
        np.load(partner_root() / "mean_wind_stress.npz") as old,
        np.load(partner_root() / "mean_wind_stress_new.npz") as new,
    ):
        for key in ["tau_x", "tau_y"]:
            report["source_difference_vs_archive_difference"][key] = paired(
                recovered["new"][key] - recovered["old"][key],
                new[key] - old[key],
                ocean,
            )
    # Compare the newly identified 2005–2020 mean-rate source with the previous
    # longer-record source on exactly the same dates at one bounded ocean tile.
    earlier = Path(
        "/Users/keisha/Desktop/globetest/backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc"
    )
    if earlier.exists():
        report["earlier_source_tile_comparison"] = {}
        with (
            xr.open_dataset(earlier) as previous,
            xr.open_dataset(new_source) as current,
        ):
            selected = previous.sel(valid_time=slice("2005-01-01", "2020-12-31"))
            assert np.array_equal(selected.valid_time, current.valid_time)
            for key in ["avg_iews", "avg_inss"]:
                a = (
                    selected[key]
                    .isel(latitude=slice(176, 180), longitude=slice(800, 804))
                    .values
                )
                b = (
                    current[key]
                    .isel(latitude=slice(176, 180), longitude=slice(800, 804))
                    .values
                )
                report["earlier_source_tile_comparison"][key] = paired(
                    a, b, np.ones(a.shape, dtype=bool)
                )
    report["inputs_unchanged"] = all(
        fingerprint(Path(p)) == v for p, v in hashes.items()
    )
    assert report["inputs_unchanged"]
    (output / "verification.json").write_text(
        json.dumps(
            report,
            indent=2,
            allow_nan=False,
            default=lambda v: v.item() if isinstance(v, np.generic) else v.tolist(),
        )
    )
    make_figures(output, ocean)
    return report


def make_figures(output, ocean):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fields = {
        name: dict(np.load(output / f"{name}_reconstruction.npz"))
        for name in ["old", "new"]
    }
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
    for col, key in enumerate(["tau_x", "tau_y"]):
        for row, (name, limit, unit) in enumerate(
            [(key, 0.02, "N m⁻²"), ("w_strict", 20, "m yr⁻¹")]
        ):
            # The lower panels repeat the same pumping difference to contrast masks.
            if row:
                name = "w_strict" if col == 0 else "w_reference"
            delta = fields["new"][name] - fields["old"][name]
            if row:
                delta = delta * 31557600
            else:
                delta = np.where(ocean, delta, np.nan)
            ax = axes[row, col]
            im = ax.pcolormesh(
                fields["old"]["longitude"],
                fields["old"]["latitude"],
                delta,
                shading="nearest",
                cmap="RdBu_r",
                vmin=-limit,
                vmax=limit,
                rasterized=True,
            )
            ax.set(
                title=f"New − old: {name}",
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
                facecolor="#dddddd",
            )
            fig.colorbar(im, ax=ax, shrink=0.7, label=unit)
    fig.suptitle(
        "2005–2020 source-product differences\nGrey = unavailable; display limits do not clip data"
    )
    fig.savefig(output / "source_differences.png", dpi=160)
    plt.close(fig)
