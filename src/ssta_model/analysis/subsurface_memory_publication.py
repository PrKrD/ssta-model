"""Compact V04-C publication and read-only saved-coefficient verification."""

import subprocess

import numpy as np
import xarray as xr

from ssta_model.analysis.expanded_forcing import anomalies
from ssta_model.analysis.prescribed_subsurface_response import verify as verify_previous
from ssta_model.analysis.subsurface_memory import eligible_history
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.historical_transport import verify_records
from ssta_model.subsurface_memory_assessment import (
    DESTINATION,
    NAMES,
    REPORT,
    SOURCES,
    config,
    load_inputs,
)


def summaries(root):
    out = root / DESTINATION
    stats = read(out / "heldout_statistics.json")
    result = {}
    for name in NAMES:
        result[name] = {}
        for group in stats[f"0 / {name}"]["metrics"]:
            rows = [stats[f"{f} / {name}"]["metrics"][group] for f in range(3)]
            simple = [k for k, v in rows[0].items() if isinstance(v, (int, float))]
            row = {k: float(np.mean([r[k] for r in rows])) for k in simple}
            row["variance_retention"] = (
                row["predicted_local_variance_K2"] / row["target_local_variance_K2"]
            )
            row["fold_tendency_MSE_K2_day2"] = [r["tendency_MSE_K2_day2"] for r in rows]
            row["fold_temperature_MSE_K2"] = [r["temperature_MSE_K2"] for r in rows]
            row["tendency_skill_vs_zero"] = 1 - row["tendency_MSE_K2_day2"] / np.mean(
                [
                    stats[f"{f} / Z"]["metrics"][group]["tendency_MSE_K2_day2"]
                    for f in range(3)
                ]
            )
            row["source_local_lag1"] = [
                r["source_structure_K"]["mean_local_lag1"] for r in rows
            ]
            row["residual_local_lag1"] = [
                r["residual_structure_K"]["mean_local_lag1"] for r in rows
            ]
            result[name][group] = row
    save(
        out / "comparison_summary.json",
        {
            "normalization": "Equal48-month folds on identical support; ratios use fold-mean variances. Persistence and EOFs remain within each fold; never concatenate fold climates.",
            "metrics": result,
        },
    )
    return result


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    if (out / "figure_1.png").exists():
        raise FileExistsError("Preserve completed figures")
    summary = summaries(root)
    rel = read(out / "prefit_relationships.json")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for kind in ["raw", "current_PC_removed"]:
        for direction in ["layer_leads_base", "base_leads_layer"]:
            axes[0].plot(
                [0, 1, 3, 6, 12],
                [
                    np.mean(
                        [
                            rel[f"{f} / {kind}"]["lagged_temperature_relationships"][
                                f"{direction} / {lag}"
                            ]["Global"]["mean_local_r"]
                            for f in range(3)
                        ]
                    )
                    for lag in [0, 1, 3, 6, 12]
                ],
                "o-",
                label=f"{kind}: {direction}",
            )
    axes[0].set(
        xlabel="Lag, months",
        ylabel="Area-mean local correlation",
        title="Held-out layer/base association",
    )
    axes[0].legend(fontsize=6)
    pc = rel["1 / raw / PC_lag0"]
    for hemi in ["north", "south"]:
        axes[1].plot(
            np.arange(1, 25),
            pc[f"{hemi} / Global"]["area_mean_absolute_local_r"],
            label=hemi,
        )
    axes[1].set(
        xlabel="Current PC mode",
        ylabel="Area-mean absolute local r",
        title="Base/PC association, middle fold",
    )
    axes[1].legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    x = np.arange(len(NAMES))
    for f in range(3):
        axes[0].plot(
            x,
            [summary[n]["Global"]["fold_tendency_MSE_K2_day2"][f] for n in NAMES],
            "o-",
            label=f"Fold {f + 1}",
        )
    stats = read(out / "heldout_statistics.json")
    for label, key in [
        ("Predicted", "exchange_structure_K_day"),
        ("Observed", "observed_exchange_structure_K_day"),
        ("Zero", "zero_exchange_structure_K_day"),
    ]:
        axes[1].plot(
            x,
            [
                np.mean(
                    [
                        stats[f"{f} / {n}"]["metrics"]["Global"][key][
                            "area_mean_local_variance"
                        ]
                        for f in range(3)
                    ]
                )
                for n in NAMES
            ],
            "o-",
            label=label,
        )
    for ax in axes:
        ax.set(xticks=x, xticklabels=NAMES)
        ax.tick_params(axis="x", rotation=35, labelsize=7)
        ax.legend()
    axes[0].set(
        ylabel="Incoming tendency MSE, K²/day²", title="Identical held-out targets"
    )
    axes[1].set(
        ylabel="Local exchange variance, K²/day²", title="Sampled generalized exchange"
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    with xr.open_dataset(out / "coefficients_and_diagnostic_maps.nc") as d:
        d = d.load()
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for n in NAMES[2:]:
        a = d.pooled_memory.sel(closure=n).values.sum(-1)
        for h in range(3):
            axes[0].plot(np.arange(3) + h * 0.04, a[:, h], "o-", label=f"{n} H{h + 1}")
    axes[0].axhline(1, color="black", linestyle="--")
    axes[0].set(
        xlabel="Fold index", ylabel="a1 + aL", title="Low-frequency feedback diagnostic"
    )
    axes[0].legend(fontsize=5)
    for n in NAMES:
        axes[1].plot(
            np.arange(3), summary[n]["Global"]["residual_local_lag1"], "o-", label=n
        )
    axes[1].set(
        xlabel="Fold index",
        ylabel="Area-mean residual lag1",
        title="Unresolved persistence",
    )
    axes[1].legend(fontsize=6)
    value = (
        d.diagnostic_maps.sel(closure="M_constrained", metric="residual_variance_K2")
        .mean("fold")
        .values
    )
    artist = axes[2].scatter(
        d.longitude,
        d.latitude,
        c=value,
        s=1,
        vmin=0,
        vmax=float(np.quantile(value, 0.99)),
        cmap="viridis",
    )
    axes[2].set(
        xlabel="Longitude, °E",
        ylabel="Latitude, °N",
        title="Constrained M residual variance",
    )
    fig.colorbar(artist, ax=axes[2], label="K² (p99 colour ceiling)")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 3}


def verify_product(root):
    """Reconstruct held-out predictions from saved slopes, not refitted slopes."""
    out = root / DESTINATION
    data = load_inputs(root)
    stats = read(out / "heldout_statistics.json")
    dates = read(out / "fold_dates_and_lags.json")
    with xr.open_dataset(out / "coefficients_and_diagnostic_maps.nc") as d:
        d = d.load()
    np.testing.assert_array_equal(d.cell.values, data["cells"])
    np.testing.assert_array_equal(d.closure.values, NAMES)
    months = data["months"]
    years = months.astype("datetime64[Y]").astype(int) + 1970
    bins = np.digitize(data["depth"], [50, 150])
    north = data["lat"] > 0
    max_error = 0.0
    for fold, (lo, hi) in enumerate([(2004, 2009), (2009, 2014), (2014, 2019)]):
        test = (years >= lo) & (years < hi)
        train = np.flatnonzero(~test)
        y, _ = anomalies(data["base"], months, train)
        t, _ = anomalies(data["layer"], months, train)
        targets, recent, long = eligible_history(months, test)
        assert len(targets) == 48
        assert len(eligible_history(months, ~test)[0]) == [108, 96, 108][fold]
        np.testing.assert_array_equal(
            months[targets].astype(str), dates[str(fold)]["heldout_targets"]
        )
        np.testing.assert_array_equal(
            months[recent].astype(str), dates[str(fold)]["recent_history_dates"]
        )
        np.testing.assert_array_equal(
            months[long].astype(str), dates[str(fold)]["long_history_dates"]
        )
        for name in NAMES:
            coef = d.pooled_memory.sel(fold=fold, closure=name).values
            beta = d.local_PC_slopes.sel(fold=fold, closure=name).values
            if name in ["M_constrained", "AM_constrained"]:
                assert np.all(coef >= 0) and np.all(coef.sum(1) <= 1 + 1e-14)
            p = t[recent] * coef[bins, 0] + np.mean(t[long], 1) * coef[bins, 1]
            for hemi in [True, False]:
                u = north == hemi
                p[:, u] += data["pc"][hemi][targets] @ beta[:, u]
            mse = np.mean((p - y[targets]) ** 2, 0)
            stored = d.diagnostic_maps.sel(
                fold=fold, closure=name, metric="MSE_K2"
            ).values
            max_error = max(max_error, float(np.max(abs(mse - stored))))
            np.testing.assert_allclose(mse, stored, atol=2e-14, rtol=2e-13)
            row = stats[f"{fold} / {name}"]["metrics"]["Global"]
            np.testing.assert_allclose(
                np.average(mse * (86400 * data["rate"]) ** 2, weights=data["area"]),
                row["tendency_MSE_K2_day2"],
                rtol=3e-13,
            )
    assert all(
        r["zero_state_exact"]
        for r in read(out / "zero_state_and_feedback_checks.json").values()
    )
    return {
        "passed": True,
        "saved_closures_reconstructed": 18,
        "max_map_MSE_reassembly_difference_K2": max_error,
        "training_targets": [108, 96, 108],
        "heldout_targets": [48, 48, 48],
    }


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verification")
    assert read(out / "analysis_complete.json")["complete"]
    assert read(out / "software_verification.json")["passed"]
    assert read(out / "scientific_verification.json")["passed"]
    assert (root / REPORT).is_file()
    snapshot(root, out / "publication_sources", [*SOURCES, REPORT])
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "offline_assessment_complete": True,
            "new_integrations": 0,
            "candidate_promoted": False,
            "scientific_decision": read(out / "scientific_decision.json"),
        },
    )
    assert (
        sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
        < config(root)["output"]["maximum_incremental_bytes"]
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {p: checksum(root / p) for p in [*SOURCES, REPORT]},
    )
    return {"sealed": True}


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    verify_records(root, read(out / "integrity.json"))
    verify_records(root, read(out / "external_inputs.json"))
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
    prior = verify_previous(root)
    return {
        "verified": True,
        "product_checks": verify_product(root),
        "prior": prior,
        "preserved_records": len(read(out / "preservation_before.json")),
        "sealed_records": len(read(out / "integrity.json")),
        "globetest_unchanged": True,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }
