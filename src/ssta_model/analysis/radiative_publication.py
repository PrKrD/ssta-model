"""Compact reporting and immutable sealing for the opt-in radiation study."""

import subprocess

import numpy as np

from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.historical_transport import verify_records
from ssta_model.radiative_forcing import (
    BASINS,
    DESTINATION,
    REPORT,
    SOURCES,
)
from ssta_model.transport_boundary_diagnosis import verify as verify_previous

PUBLICATION_SOURCE = "src/ssta_model/analysis/radiative_publication.py"
RECOVERY_SOURCE = "src/ssta_model/analysis/radiative_recovery.py"


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    if (out / "figure_1.png").exists():
        raise FileExistsError("Retain existing figures")
    metrics = read(out / "regression_metrics.json")
    gate = read(out / "offline_gate.json")
    diagnostics = read(out / "common_forcing_diagnostics.json")
    covariance = read(out / "native_component_covariance.json")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    x = np.arange(5)
    for n in ["shortwave", "longwave", "radiation"]:
        axes[0].plot(
            x,
            [
                100 * metrics[f"{i} / {n} / tendency / Global / all"]["skill_vs_zero"]
                for i in x
            ],
            "o-",
            label=n,
        )
    axes[0].axhline(0, color="black", linewidth=0.6)
    axes[0].set(xlabel="Held-out block", ylabel="Tendency skill versus zero (%)")
    axes[0].legend()
    axes[1].bar(x, 100 * np.array(gate["fold_combined_MSE_reduction_fraction"]))
    axes[1].axhline(0, color="black", linewidth=0.6)
    axes[1].set(
        xlabel="Held-out block",
        ylabel="Combined-tendency MSE reduction (%)",
        title="Identical radiation-inclusive target",
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    names = covariance["components"]
    v = (
        max(
            abs(np.array(covariance["matrices"][f"{kind} / tendency / Global"])).max()
            for kind in ["target", "reconstructed"]
        )
        * 1e6
    )
    for ax, kind in zip(axes, ["target", "reconstructed"]):
        matrix = np.array(covariance["matrices"][f"{kind} / tendency / Global"]) * 1e6
        im = ax.imshow(matrix, cmap="RdBu_r", vmin=-v, vmax=v)
        for i in range(4):
            for j in range(4):
                ax.text(
                    j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=8
                )
        ax.set(
            xticks=np.arange(4),
            yticks=np.arange(4),
            xticklabels=names,
            yticklabels=names,
            title=kind,
        )
        plt.colorbar(im, ax=ax, label="10⁻⁶ K²/day²")
    fig.suptitle("Signed local component covariance; physical-area average")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for label, name in [
        ("No radiation", "radiation_omitted"),
        ("With radiation", "combined"),
    ]:
        values = [diagnostics[f"reconstructed / {name} / {r}"] for r in BASINS]
        for ax, key in zip(
            axes,
            ["area_mean_local_variance_K2_day2", "mean_local_lag1", "EOF5_fraction"],
        ):
            ax.plot(np.arange(4), [d[key] for d in values], "o-", label=label)
    for ax, title in zip(
        axes,
        [
            "Local tendency variance (K²/day²)",
            "Mean local monthly lag1",
            "First-five EOF fraction",
        ],
    ):
        ax.set(
            xticks=np.arange(4),
            xticklabels=["N Atlantic", "N Pacific", "S Atlantic", "S Indian"],
            title=title,
        )
        ax.tick_params(axis="x", labelrotation=25)
    axes[0].legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 3}


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verification")
    gate = read(out / "offline_gate.json")
    if gate["passed"]:
        raise RuntimeError(
            "The authorized conditional ocean experiment must be completed before finalization"
        )
    assert read(out / "offline_complete.json")["complete"]
    assert read(out / "software_verification.json")["passed"]
    assert not (out / "model").exists() and not (out / "control").exists()
    snapshot(
        root,
        out / "publication_sources",
        [*SOURCES, PUBLICATION_SOURCE, RECOVERY_SOURCE, REPORT],
    )
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "offline_investigation_complete": True,
            "integration_gate_passed": False,
            "integration_authorized_by_gate": False,
            "new_integrations": 0,
            "production_candidate_promoted": False,
            "V03B_seasonal_rejection_unchanged": True,
        },
    )
    assert sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) < 900_000_000
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {
            n: checksum(root / n)
            for n in [*SOURCES, PUBLICATION_SOURCE, RECOVERY_SOURCE, REPORT]
        },
    )
    return verify(root)


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    verify_records(root, read(out / "external_inputs.json"))
    if (out / "summary_recovery_external_inputs.json").exists():
        verify_records(root, read(out / "summary_recovery_external_inputs.json"))
    verify_records(root, read(out / "integrity.json"))
    for name in [
        "execution_sources",
        "summary_recovery_sources",
        "summary_continuation_sources",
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
