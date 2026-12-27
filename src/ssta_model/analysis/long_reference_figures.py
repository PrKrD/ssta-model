"""Three fixed-family scientific figures from accepted offline products only."""

from pathlib import Path

import matplotlib
import numpy as np
import xarray as xr

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.atmospheric_forcing_characterization import read


def figures(root, *, use_sealed=False):
    from ssta_model.analysis import long_reference as analysis

    r = Path(root)
    for stage in ("observations", "primary", "spectra"):
        analysis._run(r, stage, use_sealed=use_sealed, verify_only=True)
    out = r / analysis.V2
    a = out / "primary"
    parent = r / analysis.OUT / "analysis" if use_sealed else out / "aggregate"
    f = out / "figures"
    f.mkdir()

    def finish(fig, name):
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            path = f / (name + "." + ext)
            if path.exists():
                raise FileExistsError(
                    "Preserve existing rendering before regeneration: " + str(path)
                )
            fig.savefig(path, dpi=150)
        plt.close(fig)

    def window(name):
        return read(out / "observations" / "windows/O02_Feb2008_60" / (name + ".json"))[
            "result"
        ]

    geom, cells, area, groups, W, R = common_geometry(r)
    with xr.open_dataset(a / "selected_native_difference_maps.nc") as d:
        physical = d.physical_cell.values
        lat = geom["lat"][physical]
        lon = (geom["lon"][physical] + 180) % 360 - 180
        fig, axs = plt.subplots(2, 2, figsize=(12, 7))
        for ax, key, title in [
            (axs[0, 0], "delta_T", "L0 minus B0: initial1Feb2008"),
            (axs[0, 1], "delta_C", "Control history: initial1Feb2008"),
        ]:
            values = d[key].values[0]
            scale = float(abs(values).max())
            scale = scale if scale > 0 else 1
            m = ax.scatter(
                lon,
                lat,
                c=values,
                s=1,
                cmap="RdBu_r",
                vmin=-scale,
                vmax=scale,
                rasterized=True,
            )
            fig.colorbar(m, ax=ax, label="Fixed-layer anomaly difference K")
            ax.set_title(title)
            ax.set_xlabel("Longitude")
            ax.set_ylabel("Latitude")
    evolution = read(a / "difference_evolution.json")
    for key, color in [("delta_T", "tab:blue"), ("delta_C", "tab:orange")]:
        row = evolution[key]["native/Global"]
        axs[1, 0].plot(
            range(61), row["area_RMS_K"], color=color, label=key + " area RMS"
        )
        axs[1, 0].plot(
            range(61),
            row["volume_RMS_K"],
            color=color,
            linestyle="--",
            label=key + " volume RMS",
        )
        axs[1, 1].plot(
            range(61),
            np.array(row["signed_heat_difference_J"]) / 1e21,
            color=color,
            label=key,
        )
    axs[1, 0].set_ylabel("Actual native RMS difference K")
    axs[1, 1].set_ylabel("Signed native heat difference10²¹J")
    for ax in axs[1]:
        ax.set_xlabel("Completed calendar intervals since1Feb2008")
        ax.legend(fontsize=8)
    finish(fig, "family1_initial_history_difference")

    names = ["Argo_A", "B0", "L0", "B_control", "L_control"]
    records = {n: window(n) for n in names}
    colors = ["black", "tab:gray", "tab:blue", "tab:orange", "tab:red"]
    hs = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    fig, axs = plt.subplots(2, 2, figsize=(12, 7))
    for i, (name, col) in enumerate(zip(names, colors)):
        axs[0, 0].bar(
            np.arange(4) + 0.15 * (i - 2),
            [records[name]["regions"][g]["area_mean_local_variance_K2"] for g in hs],
            width=0.15,
            color=col,
            label=name,
        )
        axs[0, 1].plot(
            range(1, 13),
            records[name]["regions"]["Global"]["area_mean_local_acf"],
            color=col,
            label=name,
        )
    axs[0, 0].set_xticks(range(4), hs, rotation=12)
    axs[0, 0].set_ylabel("Area-mean local variance K²")
    axs[0, 0].legend(fontsize=7)
    axs[0, 1].set_xlabel("Lag months")
    axs[0, 1].set_ylabel("Area-mean local autocorrelation")
    axs[0, 1].legend(fontsize=7)
    with xr.open_dataset(
        r / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        lat = d.latitude.values
        lon = (d.longitude.values + 180) % 360 - 180
    with xr.open_dataset(a / "primary_variance_maps.nc") as d:
        for ax, values, title in [
            (
                axs[1, 0],
                np.log10(
                    d.L0_local_variance_K2.values / d.Argo_A_local_variance_K2.values
                ),
                "log10 local variance ratio L0/ArgoA",
            ),
            (
                axs[1, 1],
                d.L0_local_variance_K2.values - d.B0_local_variance_K2.values,
                "History effect: VarL0 minus VarB0,K²",
            ),
        ]:
            scale = float(np.nanmax(abs(values)))
            m = ax.scatter(
                lon,
                lat,
                c=values,
                s=2,
                cmap="RdBu_r",
                vmin=-scale,
                vmax=scale,
                rasterized=True,
            )
            fig.colorbar(m, ax=ax)
            ax.set_title(title, fontsize=10)
            ax.set_xlabel("Longitude")
            ax.set_ylabel("Latitude")
    finish(fig, "family2_adequacy_depth_structure")

    fig, axs = plt.subplots(2, 2, figsize=(12, 7))
    for name, color in [("L0", "tab:blue"), ("L_control", "tab:orange")]:
        with xr.open_dataset(parent / (name + "_common.nc")) as d:
            axs[0, 0].plot(
                d.endpoint_time.values,
                d.temperature_anomaly.values @ (area / area.sum()),
                color=color,
                label=name,
            )
        full = read(
            out / "spectra" / "spectra/full479" / (name + "_primary_mean_removed.json")
        )["result"]["results"]["Global"]
        fr = np.array(full["frequency_cycles_per_year"])
        density = np.array(full["local_area_mean_density_K2_per_cycle_year"])
        axs[0, 1].loglog(fr[1:], density[1:], color=color, label=name + "479months")
        for gidx, g in enumerate(["H_lt50", "H_50_150", "H_ge150"]):
            row = read(
                out
                / "spectra"
                / "spectra/full479"
                / (name + "_primary_mean_removed.json")
            )["result"]["results"][g]
            bands = [
                row["bands"][n]["local_band_variance_K2"]
                for n in ["longer_than7yr", "1to7yr", "subannual"]
            ]
            axs[1, 1].bar(
                np.arange(3) + gidx * 4 + (-0.17 if name == "L0" else 0.17),
                bands,
                width=0.34,
                color=color,
                label=name if gidx == 0 else None,
            )
    for name, color in [
        ("Argo", "black"),
        ("L0", "tab:blue"),
        ("L_control", "tab:orange"),
    ]:
        row = read(
            out
            / "spectra"
            / "spectra/Argo_full2004_2018"
            / (name + "_primary_mean_removed.json")
        )["result"]["results"]["Global"]
        fr = np.array(row["frequency_cycles_per_year"])
        density = np.array(row["local_area_mean_density_K2_per_cycle_year"])
        axs[1, 0].loglog(
            fr[1:], density[1:], color=color, label=name + "180matchedmonths"
        )
    axs[0, 0].set_title("Actual common-support regional mean,initial included")
    axs[0, 0].set_ylabel("K")
    axs[0, 0].legend()
    axs[0, 1].set_title("Full479months:model/control only,5bins>7yr")
    axs[1, 0].set_title("Matched2004–2018,180months:2bins>7yr")
    for ax in [axs[0, 1], axs[1, 0]]:
        ax.set_xlabel("Nominal monthly frequency cycles/year")
        ax.set_ylabel("Local area-mean density K²/(cycle/year)")
        ax.legend(fontsize=8)
    axs[1, 1].set_xticks(
        np.r_[np.arange(3), np.arange(3) + 4, np.arange(3) + 8],
        [">7yr", "1–7yr", "<1yr"] * 3,
    )
    axs[1, 1].set_ylabel("Absolute full479month band variance K²")
    axs[1, 1].set_title("Original effective-H groups:shallow / intermediate / deep")
    axs[1, 1].legend(fontsize=8)
    finish(fig, "family3_long_variability_spectra")
