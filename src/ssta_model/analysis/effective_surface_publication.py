"""Compact summaries, figures and immutable publication for V03-H."""

import subprocess

import numpy as np

from ssta_model.analysis.effective_surface_exchange import averaging_windows
from ssta_model.analysis.surface_feedback_publication import verify as verify_previous
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import (
    DESTINATION,
    REPORT,
    SOURCES,
    config,
    folds,
)
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.historical_transport import verify_records

SOURCE = "src/ssta_model/analysis/effective_surface_publication.py"
SST_MODELS = ["A_identity", "B_constant", "C_season_H"]
Q_MODELS = [
    "direct_raw",
    "current_raw_minus_gamma_T",
    "adjusted_identity",
    "B_constant",
    "C_season_H",
]


def summaries(root):
    out = root / DESTINATION
    if (out / "comparison_summary.json").exists():
        raise FileExistsError("Retain completed summaries")
    metrics = read(out / "heldout_metrics.json")
    summary = {}
    for key, row in metrics.items():
        if not key.startswith("0 / "):
            continue
        suffix = key[4:]
        rows = [metrics[f"{i} / {suffix}"] for i in range(3)]
        aggregate = {
            n: float(np.mean([r[n] for r in rows]))
            for n in [
                "mse",
                "bias",
                "mean_absolute_local_bias",
                "target_variance",
                "predicted_variance",
                "zero_MSE",
                "correlation",
            ]
        }
        aggregate["variance_retention"] = (
            aggregate["predicted_variance"] / aggregate["target_variance"]
        )
        aggregate["fold_MSE"] = [r["mse"] for r in rows]
        aggregate["fold_bias"] = [r["bias"] for r in rows]
        summary[suffix] = aggregate
    save(
        out / "comparison_summary.json",
        {
            "normalization": "Equal60-month held-out blocks on identical support/area. Variance ratios use the ratio of fold-mean local variances, not the mean of ratios. MSE retains climate-reference bias.",
            "metrics": summary,
        },
    )
    times = read(out / "timescale_correspondence.json")
    aggregate = {}
    for key, row in times.items():
        if not key.startswith("0 / "):
            continue
        suffix = key[4:]
        aggregate[suffix] = {}
        for region in row:
            rows = [times[f"{i} / {suffix}"][region] for i in range(3)]
            result = {
                n: float(np.mean([r[n] for r in rows]))
                for n in [
                    "correlation",
                    "SST_variance_K2",
                    "layer_variance_K2",
                    "difference_MSE_K2",
                    "gamma_difference_MSE_W2_m4",
                ]
            }
            result["correlation_fold_range"] = [
                min(r["correlation"] for r in rows),
                max(r["correlation"] for r in rows),
            ]
            result["variance_ratio"] = (
                result["SST_variance_K2"] / result["layer_variance_K2"]
            )
            result["RMS_K"] = float(np.sqrt(result["difference_MSE_K2"]))
            result["flux_mismatch_RMS_W_m2"] = float(
                np.sqrt(result["gamma_difference_MSE_W2_m4"])
            )
            result["samples_per_cell_per_fold"] = rows[0]["sample_counts"]
            aggregate[suffix][region] = result
    save(
        out / "timescale_summary.json",
        {
            "normalization": "Area means of within-block local correlations and population variances, then equal-block averages. Never correlate a concatenation of fold-specific climates. Annual each block N=5, local winter N=4 north/5 south.",
            "metrics": aggregate,
        },
    )
    months = np.datetime64("2004-01", "M") + np.arange(180)
    windows = {}
    for fold, (train, test) in enumerate(folds(months)):
        record = {
            "training_months": months[train].astype(str).tolist(),
            "heldout_months": months[test].astype(str).tolist(),
            "averaging_windows": {},
        }
        for north in [True, False]:
            h = "north" if north else "south"
            record["averaging_windows"][h] = {}
            for kind in ["monthly", "seasonal", "annual", "local_winter"]:
                record["averaging_windows"][h][kind] = [
                    months[test][w].astype(str).tolist()
                    for w in averaging_windows(months[test], kind, north)
                ]
        windows[str(fold)] = record
    save(out / "fold_dates_and_averaging_windows.json", windows)
    return {"summaries_complete": True}


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    if (out / "figure_1.png").exists():
        raise FileExistsError("Retain existing figures")
    snapshot(root, out / "publication_analysis_sources", [*SOURCES, SOURCE])
    summaries(root)
    times = read(out / "timescale_summary.json")["metrics"]
    summary = read(out / "comparison_summary.json")["metrics"]
    coeff = read(out / "pooled_coefficients.json")
    residual = read(out / "unresolved_residuals.json")
    kinds = ["monthly", "seasonal", "annual", "local_winter"]
    labels = ["Monthly", "3-month", "Annual", "Local winter"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for comparator, label in [("s", "Area SST"), ("sv", "Volume-matched SST")]:
        axes[0].plot(
            np.arange(4),
            [times[f"{comparator} / {k}"]["Global"]["correlation"] for k in kinds],
            "o-",
            label=label,
        )
        axes[1].plot(
            np.arange(4),
            [
                times[f"{comparator} / {k}"]["Global"]["flux_mismatch_RMS_W_m2"]
                for k in kinds
            ],
            "o-",
            label=label,
        )
    for ax, title in zip(
        axes,
        ["Within-block mean local SST–layer correlation", "RMS γ(SST−layer), W/m²"],
    ):
        ax.set(xticks=np.arange(4), xticklabels=labels, title=title)
        ax.legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    x = np.arange(3)
    for model in SST_MODELS:
        axes[0].plot(
            x,
            summary[f"SST / {model} / K / all / Global"]["fold_MSE"],
            "o-",
            label=model.replace("_", " "),
        )
    for model in Q_MODELS:
        axes[1].plot(
            x,
            summary[f"Q / {model} / tendency / all / Global"]["fold_MSE"],
            "o-",
            label=model.replace("_", " "),
        )
    for ax, title, ylabel in zip(
        axes,
        [
            "Identical held-out SST target",
            "Identical held-out turbulent-exchange target",
        ],
        ["MSE K²", "MSE K²/day²"],
    ):
        ax.set(
            xticks=x,
            xticklabels=["2004–08", "2009–13", "2014–18"],
            title=title,
            ylabel=ylabel,
        )
        ax.legend(fontsize=7)
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(14, 5))
    values = np.array(
        [[v["coefficient"] for v in coeff[str(i)]["C"]] for i in range(3)]
    ).T
    im = axes[0].imshow(
        values,
        cmap="RdBu_r",
        vmin=-max(abs(values).max(), 1),
        vmax=max(abs(values).max(), 1),
        aspect="auto",
    )
    axes[0].set(
        xticks=x,
        xticklabels=["04–08", "09–13", "14–18"],
        yticks=np.arange(12),
        yticklabels=[
            f"{s} {h}"
            for s in ["Winter", "Spring", "Summer", "Autumn"]
            for h in ["H<50", "H50–150", "H≥150"]
        ],
        title="Twelve pooled C coefficients",
    )
    for i in range(12):
        for j in range(3):
            axes[0].text(
                j, i, f"{values[i, j]:.2f}", ha="center", va="center", fontsize=6
            )
    fig.colorbar(im, ax=axes[0], label="a (dimensionless)")
    for sample in ["training", "heldout"]:
        rms = [
            np.sqrt(
                np.mean(
                    [
                        residual[f"{i} / {m} / {sample} / Global"]["residual_RMS_K"]
                        ** 2
                        for i in range(3)
                    ]
                )
            )
            for m in SST_MODELS
        ]
        axes[1].plot(x, rms, "o-", label=sample)
    axes[1].set(
        xticks=x,
        xticklabels=["A", "B", "C"],
        title="Unresolved SST residual RMS",
        ylabel="K",
    )
    axes[1].legend()
    for quantity, label in [
        ("mean_local_correlation_T", "Layer T"),
        ("mean_local_correlation_Q", "Turbulent Q"),
    ]:
        axes[2].plot(
            x,
            [
                np.mean(
                    [
                        residual[f"{i} / {m} / heldout / Global"][quantity]
                        for i in range(3)
                    ]
                )
                for m in SST_MODELS
            ],
            "o-",
            label=label,
        )
    axes[2].axhline(0, color="black", linewidth=0.5)
    axes[2].set(
        xticks=x, xticklabels=["A", "B", "C"], title="Held-out residual correlations"
    )
    axes[2].legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 3}


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verify")
    assert read(out / "analysis_complete.json")["complete"]
    assert read(out / "software_verification.json")["passed"]
    decision = read(out / "scientific_decision.json")
    assert decision["recommendation"] in [
        "retain_reference",
        "investigate_constant_B",
        "investigate_season_H_C",
    ]
    assert (
        sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
        < config(root)["output"]["maximum_incremental_bytes"]
    )
    snapshot(root, out / "publication_sources", [*SOURCES, SOURCE, REPORT])
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "offline_formulation_assessment_complete": True,
            "recommendation": decision["recommendation"],
            "new_integrations": 0,
            "gamma_calibrated": False,
            "candidate_promoted": False,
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
    verify_records(root, read(out / "integrity.json"))
    for name in [
        "execution_sources",
        "publication_analysis_sources",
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
