"""Compact additional checks, figures and immutable V03-G publication."""

import subprocess

import numpy as np
import xarray as xr

from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.radiative_publication import verify as verify_previous
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.historical_transport import verify_records
from ssta_model.surface_feedback_diagnosis import (
    DESTINATION,
    REPORT,
    SOURCES,
    config,
    groups,
)

SOURCE = "src/ssta_model/analysis/surface_feedback_publication.py"


def coefficient_review(root):
    out = root / DESTINATION
    cfg = config(root)
    acfg = annual_config(root)
    if (out / "coefficient_diagnostics.json").exists():
        raise FileExistsError("Retain completed review")
    gamma = cfg["physics"]["gamma"]
    acc = {}
    checks = {}
    current = read(out / "forcing_metrics.json")
    previous = read(root / acfg["inputs"]["v03b"] / "regression_metrics.json")
    maximum = 0.0
    for i in range(5):
        for region in REGION_NAMES:
            a = current[f"{i} / raw / tendency / {region} / all"]
            b = previous[f"{i} / 24_annual / test / turbulent / K_day / {region} / all"]
            for quantity in [
                "mean_square_error",
                "target_variance",
                "reconstructed_variance",
            ]:
                np.testing.assert_allclose(
                    a[quantity], b[quantity], rtol=2e-10, atol=2e-16
                )
                maximum = max(maximum, abs(a[quantity] - b[quantity]))
    for h in ["north", "south"]:
        with (
            xr.open_dataset(out / "coefficients" / f"{h}.nc") as n,
            xr.open_dataset(
                root / cfg["inputs"]["reference"] / "coefficients" / f"{h}_runtime.nc"
            ) as old,
            xr.open_dataset(
                root / acfg["inputs"]["reference"] / f"{h}_geometry_initial.nc"
            ) as g,
            xr.open_dataset(root / acfg["inputs"][f"{h}_basis"]) as basis,
        ):
            active = g.active.values.astype(bool).ravel()
            area = g.area.values.ravel()
            depth = g.H.values.ravel()
            masks = groups(g.latitude.values, g.longitude.values, depth)
            b = n.sst_projection.values.reshape(24, -1)
            adj = n.adjusted_turbulent.values.reshape(24, -1)
            raw = old.turbulent.values.reshape(24, -1)
            ek = old.ekman.values.reshape(24, -1)
            difference = adj - raw
            error = float(abs(difference[:, active] - gamma * b[:, active]).max())
            assert error < 1e-10
            pc = basis.standardized_pc.values
            C = np.cov(pc, rowvar=False, ddof=0)
            beta = [raw[:, active], gamma * b[:, active], ek[:, active]]
            matrix = np.array(
                [[np.einsum("ki,kl,li->i", x, C, y) for y in beta] for x in beta]
            )
            norm = np.sqrt(np.sum(difference[:, active] ** 2, axis=0))
            rawnorm = np.sqrt(np.sum(raw[:, active] ** 2, axis=0))
            for region, mask in masks.items():
                use = mask[active]
                a = area[active][use]
                if not len(a):
                    continue
                row = acc.setdefault(
                    region,
                    {
                        "area": 0.0,
                        "coefficient_difference_L2_sum": 0.0,
                        "raw_coefficient_L2_sum": 0.0,
                        "full_record_reconstructed_covariance_sum": np.zeros((3, 3)),
                    },
                )
                row["area"] += float(a.sum())
                row["coefficient_difference_L2_sum"] += float(a @ norm[use])
                row["raw_coefficient_L2_sum"] += float(a @ rawnorm[use])
                row["full_record_reconstructed_covariance_sum"] += np.sum(
                    matrix[:, :, use] * a[None, None], axis=2
                )
            checks[h] = {
                "maximum_saved_adjusted_minus_raw_minus_gamma_SST_slope_error": error,
                "native_support_coarse_cells": int(active.sum()),
                "finite_coefficient_maps": bool(
                    np.isfinite(b[:, active]).all()
                    and np.isfinite(adj[:, active]).all()
                ),
            }
    result = {
        r: {
            "area_m2": v["area"],
            "area_mean_coefficient_difference_L2_W_m2_per_PC": v[
                "coefficient_difference_L2_sum"
            ]
            / v["area"],
            "area_mean_raw_coefficient_L2_W_m2_per_PC": v["raw_coefficient_L2_sum"]
            / v["area"],
            "full_record_reconstructed_covariance_W2_m4": v[
                "full_record_reconstructed_covariance_sum"
            ]
            / v["area"],
        }
        for r, v in acc.items()
    }
    save(
        out / "coefficient_diagnostics.json",
        {
            "components": ["raw", "gamma_times_SST", "unchanged_Ekman"],
            "full_record_covariance": "Actual retained PC population covariance contracted with saved slopes, no full reconstruction cubes",
            "regions": result,
            "checks": checks,
            "original_V03B_raw_heldout_metrics_maximum_error_K2_day2": maximum,
        },
    )
    with (
        xr.open_dataset(out / "observation_relationship_maps.nc") as d,
        xr.open_dataset(root / cfg["inputs"]["observations"]) as obs,
    ):
        area = obs.active_overlap_area.values.ravel()[d.cell.values]
        support = {
            n: {
                "finite_cells": int(np.isfinite(v.values).sum()),
                "finite_area_m2": float(area[np.isfinite(v.values)].sum()),
            }
            for n, v in d.data_vars.items()
        }
    save(out / "observation_metric_support.json", support)
    return checks


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    if (out / "figure_1.png").exists():
        raise FileExistsError("Retain figures")
    phase = out / "publication_analysis_sources"
    if phase.exists():
        assert (
            "NameError: name 'REGION_NAMES'"
            in (out / "interrupted_publication_review.log").read_text()
        )
        assert not (out / "coefficient_diagnostics.json").exists()
        phase = out / "publication_review_continuation_sources"
    snapshot(root, phase, [*SOURCES, SOURCE])
    coefficient_review(root)
    metrics = read(out / "forcing_metrics.json")
    complexity = read(out / "forcing_complexity.json")
    obs = read(out / "observation_relationships.json")
    regions = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for name in ["raw", "adjusted"]:
        ax[0].plot(
            np.arange(4),
            [
                metrics[f"V02R_months / {name} / tendency / {r} / all"][
                    "reconstructed_variance"
                ]
                for r in regions
            ],
            "o-",
            label=name,
        )
        ax[1].plot(
            np.arange(4),
            [
                complexity[f"reconstructed / {name} / {r}"]["mean_local_lag1"]
                for r in regions
            ],
            "o-",
            label=name,
        )
    for a, title in zip(
        ax, ["Local forcing variance K²/day²", "Mean local monthly lag1"]
    ):
        a.set(
            xticks=np.arange(4),
            xticklabels=["All", "H<50", "H50–150", "H≥150"],
            title=title,
        )
        a.legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    x = np.arange(5)
    for name in ["raw", "exchange_adjusted", "exchange_raw_subtract_feedback"]:
        ax[0].plot(
            x,
            [
                metrics[f"{i} / {name} / tendency / Global / all"]["mean_square_error"]
                for i in range(5)
            ],
            "o-",
            label=name.replace("_", " "),
        )
    ax[0].set(
        title="Identical observed turbulent-exchange target",
        ylabel="MSE K²/day²",
        xlabel="Held-out block",
    )
    ax[0].legend(fontsize=7)
    for name in ["raw", "adjusted"]:
        ax[1].plot(
            x,
            [
                metrics[f"{i} / {name} / tendency / Global / all"]["skill_vs_zero"]
                for i in range(5)
            ],
            "o-",
            label=name + " target",
        )
    ax[1].set(
        title="Different targets: skills are not a selection gate",
        ylabel="Skill versus own zero anomaly",
        xlabel="Held-out block",
    )
    ax[1].legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    with xr.open_dataset(out / "observation_relationship_maps.nc") as d:
        for a, season in zip(ax[:2], ["local_winter", "local_summer"]):
            im = a.scatter(
                d.longitude,
                d.latitude,
                c=d[f"volume_matched_SST_{season}_correlation"],
                s=2,
                cmap="RdBu_r",
                vmin=-1,
                vmax=1,
            )
            a.set(
                title="SST–layer correlation: " + season.replace("_", " "),
                xlabel="Longitude degrees",
                ylabel="Latitude degrees",
            )
            fig.colorbar(im, ax=a)
    for season in ["all", "local_winter", "local_summer"]:
        ax[2].plot(
            np.arange(3),
            [
                obs[f"volume_matched_SST / {season}"][r]["slope_SST_on_layer"]
                for r in regions[1:]
            ],
            "o-",
            label=season.replace("_", " "),
        )
    ax[2].axhline(1, color="black", linewidth=0.5)
    ax[2].set(
        xticks=np.arange(3),
        xticklabels=["H<50", "H50–150", "H≥150"],
        title="Descriptive SST-on-layer slope",
    )
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 3}


def finalize(root):
    out = root / DESTINATION
    cfg = config(root)
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verify")
    assert (
        read(out / "forcing_complete.json")["complete"]
        and read(out / "observations_complete.json")["complete"]
    )
    assert read(out / "software_verification.json")["passed"]
    assert (
        read(
            root / "runs/scientific_analysis/v03f_radiative_forcing/offline_gate.json"
        )["passed"]
        is False
    )
    assert (
        sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
        < cfg["output"]["maximum_incremental_bytes"]
    )
    snapshot(root, out / "publication_sources", [*SOURCES, SOURCE, REPORT])
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "offline_diagnosis_complete": True,
            "new_integrations": 0,
            "gamma_calibrated": False,
            "radiation_rejection_preserved": True,
            "candidate_promoted": False,
            "temperature_reference": "Qualified O01-T; no noncoeval paired model/SST temperatures",
        },
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {n: checksum(root / n) for n in [*SOURCES, SOURCE, REPORT]},
    )
    return verify(root)


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    verify_records(root, read(out / "external_inputs.json"))
    verify_records(root, read(out / "additional_input_fingerprints.json"))
    verify_records(root, read(out / "integrity.json"))
    for name in [
        "execution_sources",
        "publication_analysis_sources",
        "publication_review_continuation_sources",
        "publication_sources",
    ]:
        verify_records(out / name, read(out / name / "manifest.json"))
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
    prior = verify_previous(root)
    return {
        "verified": True,
        "sealed_records": len(read(out / "integrity.json")),
        "preserved_records": len(read(out / "preservation_before.json")),
        "external_inputs": len(read(out / "external_inputs.json")),
        "globetest_unchanged": True,
        "prior": prior,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }
