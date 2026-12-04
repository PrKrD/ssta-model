"""Three focused figures, append-only sealing and read-only preservation."""

import subprocess

import numpy as np
import xarray as xr

from ssta_model.analysis.effective_surface_publication import verify as verify_previous
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.historical_transport import verify_records
from ssta_model.subsurface_anomaly_diagnosis import (
    DESTINATION,
    REPORT,
    SOURCES,
    config,
)


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    if (out / "figure_1.png").exists():
        raise FileExistsError("Preserve existing figures")
    with xr.open_dataset(out / "subsurface_anomalies.nc") as d:
        support = d.diagnostic_support.values.astype(bool)
        lat, lon = d.lat.values, d.lon.values
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        axes[0].scatter(
            lon, lat, c=support.astype(int), s=2, cmap="viridis", vmin=0, vmax=1
        )
        axes[0].set_title("Incoming-anomaly diagnostic support (yellow=retained)")
        im = axes[1].scatter(
            lon[support],
            lat[support],
            c=np.sqrt(d.base_local_variance.values[support]),
            s=2,
            cmap="viridis",
        )
        axes[1].set_title("Incoming-transport-weighted base anomaly std")
        fig.colorbar(im, ax=axes[1], label="K")
        for ax in axes:
            ax.set(
                xlabel="Longitude, °E",
                ylabel="Latitude, °N",
                xlim=(-180, 180),
                ylim=(-65, 80),
            )
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(out / f"figure_1.{ext}", dpi=150)
        plt.close(fig)
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        im = axes[0].scatter(
            lon[support],
            lat[support],
            c=d.base_layer_correlation.values[support],
            s=2,
            cmap="RdBu_r",
            vmin=-1,
            vmax=1,
        )
        fig.colorbar(im, ax=axes[0], label="Local contemporaneous r")
        axes[0].set(
            xlabel="Longitude, °E",
            ylabel="Latitude, °N",
            title="Base versus observed fixed-layer anomaly",
        )
        stats = read(out / "statistics.json")
        for label in ["base", "layer", "atmospheric_sum"]:
            axes[1].plot(
                np.arange(1, 13),
                stats["Global"][label]["area_mean_local_acf"],
                "o-",
                label=label.replace("_", " "),
            )
        axes[1].set(
            xlabel="Lag, months",
            ylabel="Area-mean local correlation",
            title="Matched dates and incoming-support footprints",
        )
        axes[1].legend()
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(out / f"figure_2.{ext}", dpi=150)
        plt.close(fig)
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        im = axes[0].scatter(
            lon[support],
            lat[support],
            c=np.sqrt(d.incoming_local_variance.values[support]),
            s=2,
            cmap="magma",
        )
        fig.colorbar(im, ax=axes[0], label="K/day")
        axes[0].set(
            xlabel="Longitude, °E",
            ylabel="Latitude, °N",
            title="Missing incoming tendency local std",
        )
        bins = ["H_lt50", "H_50_150", "H_ge150"]
        for name in [
            "incoming",
            "zero_exchange",
            "nonzero_exchange",
            "atmospheric_sum",
        ]:
            axes[1].plot(
                np.arange(3),
                [stats[b][name]["area_time_spatial_RMS_raw_K"] for b in bins],
                "o-",
                label=name.replace("_", " "),
            )
        axes[1].set(
            xticks=np.arange(3),
            xticklabels=["H<50m", "50–150m", "H≥150m"],
            ylabel="RMS tendency, K/day",
            title="Observed-field diagnostic, not simulated increments",
        )
        axes[1].legend(fontsize=8)
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(out / f"figure_3.{ext}", dpi=150)
        plt.close(fig)
    return {"figure_families": 3}


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verification")
    assert read(out / "analysis_complete.json")["complete"]
    assert read(out / "software_verification.json")["passed"]
    assert (root / REPORT).is_file()
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    assert size < config(root)["output"]["maximum_incremental_bytes"]
    snapshot(root, out / "publication_sources", [*SOURCES, REPORT])
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "offline_observational_diagnosis_complete": True,
            "vertical_support_and_calendar_checks_passed": True,
            "energy_tendency_identity_verified": True,
            "incoming_native_flux_partition": "Unknown; explicit coarse-area-proportional local-base approximation",
            "source_convention": "Qualified historical in-situ/PSS78 mean-plus-anomaly to0dbar potential temperature",
            "new_integrations": 0,
            "candidate_promoted": False,
            "recommendation": read(out / "scientific_decision.json"),
        },
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {n: checksum(root / n) for n in [*SOURCES, REPORT]}
        | read(out / "source_fingerprints.json")["inputs_and_reused_implementations"],
    )
    return {"sealed": True, "scientific_bytes_before_seal": size}


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    verify_records(root, read(out / "integrity.json"))
    for folder in ["execution_sources", "publication_sources"]:
        verify_records(out / folder, read(out / folder / "manifest.json"))
    before = read(out / "preflight.json")
    other = root.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == before["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == before["sibling_status"]
    )
    assert checksum(other / ".gitignore") == before["sibling_ignore_sha256"]
    product = verify_product(root)
    prior = verify_previous(root)
    return {
        "verified": True,
        "sealed_records": len(read(out / "integrity.json")),
        "preserved_records": len(read(out / "preservation_before.json")),
        "globetest_unchanged": True,
        "product_checks": product,
        "prior": prior,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }


def verify_product(root):
    """Independent read-only checks of saved anomalies, rates and diagnostics."""
    from ssta_model.subsurface_anomaly_diagnosis import OBSERVATIONS

    out = root / DESTINATION
    with xr.open_dataset(out / "subsurface_anomalies.nc") as d:
        assert d.sizes["time"] == 180
        np.testing.assert_array_equal(
            d.time.values.astype("datetime64[M]"),
            np.datetime64("2004-01", "M") + np.arange(180),
        )
        support = d.diagnostic_support.values.astype(bool)
        b = d.base_incoming_anomaly.values
        u = d.base_incoming_support.values.astype(bool)
        assert np.isfinite(b[:, u]).all() and np.isnan(b[:, ~u]).all()
        residual = max(float(np.max(abs(b[m::12, u].mean(0)))) for m in range(12))
        assert residual < 2e-12
        rate = d.rate.values
        np.testing.assert_allclose(
            rate * d.volume.values, d.incoming.values, rtol=3e-15, atol=1e-8
        )
        incoming = 86400 * rate[support] * b[:, support]
        with xr.open_dataset(root / OBSERVATIONS) as obs:
            t = obs.theta_prime_candidate.values.reshape(180, -1)[
                :, d.cell.values[support]
            ]
        zero = -86400 * rate[support] * t
        for label, x in [
            ("incoming", incoming),
            ("zero_exchange", zero),
            ("nonzero_exchange", incoming + zero),
        ]:
            np.testing.assert_allclose(
                np.var(x, axis=0),
                d[label + "_local_variance"].values[support],
                rtol=5e-14,
                atol=1e-18,
            )
        assert np.all(d.incoming.values[support] > 0)
        return {
            "passed": True,
            "months": 180,
            "footprints": int(support.sum()),
            "calendar_climatology_max_abs_residual_K": residual,
            "saved_tendency_variances_reconstructed": True,
        }
