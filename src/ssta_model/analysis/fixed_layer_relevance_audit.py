"""Bounded offline V04-M diagnostic; no state advancement."""


def main():
    import json
    from pathlib import Path

    import matplotlib
    import numpy as np
    import xarray as xr

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ssta_model.analysis.fixed_layer_depth_audit import (
        depth_comparison,
        slab_transfer,
    )
    from ssta_model.analysis.modern_circulation import quantiles, weighted_stats

    R = Path.cwd()
    audit_root = R / "runs/scientific_analysis/v04m_fixed_layer_depth_audit"
    D = audit_root / "relevance_v1"
    D.mkdir(exist_ok=False)
    results = {}
    fig, axes = plt.subplots(2, 3, figsize=(15, 7), layout="constrained")
    for i, h in enumerate(["north", "south"]):
        with xr.open_dataset(
            audit_root / "linked_v2" / f"{h}_linked_diagnostic_maps.nc"
        ) as ds:
            d = ds.load()
        with xr.open_dataset(
            R / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as ds:
            g = ds.load()
        a = g.area.values
        core = g.core.values == 1
        active = g.active.values == 1
        old = d.bilinear_H.values
        new = d.containing_H.values
        delta = new / old - 1
        upstream = np.r_[np.full_like(core[:1], False), core[:-1]]
        downstream = np.r_[core[1:], np.full_like(core[:1], False)]
        boundary = core & ~(
            np.roll(core, 1, 1) & np.roll(core, -1, 1) & upstream & downstream
        )
        lam = d.bilinear_lambda.values
        rapid = core & (lam >= quantiles(lam[core], a[core], [0.9])[0])
        results[h] = {
            "classifications": {
                k: depth_comparison(old, new, a, m)
                for k, m in {
                    "active": active,
                    "core": core,
                    "unsupported_fringe": active & ~core,
                    "core_boundary_adjacent": boundary,
                    "rapid_obduction_original_upper_decile": rapid,
                }.items()
            }
        }
        for j, (v, title) in enumerate(
            [
                (delta, "Relative H difference"),
                (
                    d.containing_lambda.values - d.bilinear_lambda.values,
                    "Obduction rate difference (s-1)",
                ),
                (
                    (
                        d.containing_CFL_rate_s_1.values
                        / d.bilinear_CFL_rate_s_1.values
                        - 1
                    ),
                    "CFL-rate relative difference",
                ),
            ]
        ):
            lim = np.nanpercentile(abs(v), 99)
            p = axes[i, j].pcolormesh(
                d.longitude,
                d.latitude,
                v,
                vmin=-lim,
                vmax=lim,
                cmap="RdBu_r",
                rasterized=True,
            )
            fig.colorbar(p, ax=axes[i, j])
            axes[i, j].set_title(h + " " + title)
    fig.savefig(D / "figure_1.png", dpi=150)
    plt.close(fig)
    with xr.open_dataset(audit_root / "supplement_v2/target_support.nc") as ds:
        t = ds.load()
    with xr.open_dataset(
        R / "data/processed/argo_fixed_layer/argo_fixed_layer_temperature.nc"
    ) as ds:
        b = ds.load()
    ids = np.flatnonzero(b.common_support.values.ravel() == 1)
    h = t.original_effective_H.values[ids]
    alt = t.alternative_effective_H.values[ids]
    a = t.area.values[ids]
    with xr.open_dataset(
        R
        / "runs/scientific_analysis/v04l_long_historical_reference/analysis/primary_variance_maps.nc"
    ) as ds:
        v = ds.load()
    with xr.open_dataset(
        R
        / "runs/scientific_analysis/v04l_long_historical_reference/analysis/L0_common.nc"
    ) as ds:
        q = (
            (ds.applied_atmospheric_tendency.values + ds.applied_ekman_tendency.values)
            * 1025
            * 3990
            * h[None]
            / 86400
        )
    forcing = np.fft.rfft(q - q.mean(axis=0), axis=0)
    freq = np.fft.rfftfreq(len(q), d=365.25 * 86400 / 12)
    # Actual retained forcing spectra condition independent local effective-H slab responses.
    freq = freq[:, None]
    ref = slab_transfer(h[None], freq)
    other = slab_transfer(alt[None], freq)
    power = abs(forcing) ** 2
    scale = np.full(len(power), 2.0)
    scale[0] = 1
    if len(q) % 2 == 0:
        scale[-1] = 1
    power *= scale[:, None]
    energy0 = np.sum(power * abs(ref) ** 2, axis=0) / len(q) ** 2
    energy1 = np.sum(power * abs(other) ** 2, axis=0) / len(q) ** 2
    gap = v.Argo_A_local_variance_K2.values - v.L0_local_variance_K2.values
    relative = alt / h - 1
    results["effective_H_forcing_conditioned_local_slabs"] = {}
    for name, mask in {
        "all": np.ones(len(h), bool),
        "shallow": h < 50,
        "intermediate": (h >= 50) & (h < 150),
        "deep": h >= 150,
    }.items():
        results["effective_H_forcing_conditioned_local_slabs"][name] = {
            "energy_original_K2": weighted_stats(energy0, a, mask),
            "energy_alternative_K2": weighted_stats(energy1, a, mask),
            "relative_energy_change": weighted_stats(energy1 / energy0 - 1, a, mask),
            "absolute_H_relative_difference": weighted_stats(abs(relative), a, mask),
            "L0_observation_gap_K2": weighted_stats(gap, a, mask),
        }
    mx = np.average(abs(relative), weights=a)
    my = np.average(gap, weights=a)
    results["spatial_association_not_causation"] = float(
        np.average((abs(relative) - mx) * (gap - my), weights=a)
        / np.sqrt(
            np.average((abs(relative) - mx) ** 2, weights=a)
            * np.average((gap - my) ** 2, weights=a)
        )
    )
    lat = np.repeat(b.latitude.values, b.longitude.size)[ids]
    lon = np.tile(b.longitude.values, b.latitude.size)[ids]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4), layout="constrained")
    for ax, field, title in zip(
        axes,
        [relative, gap, energy1 / energy0 - 1],
        [
            "Effective H relative difference",
            "Original-target Argo minus L0 variance (K2)",
            "Local forcing-conditioned energy relative change",
        ],
    ):
        p = ax.scatter(
            lon,
            lat,
            c=field,
            s=2,
            cmap="RdBu_r",
            vmin=-np.nanpercentile(abs(field), 99),
            vmax=np.nanpercentile(abs(field), 99),
            rasterized=True,
        )
        fig.colorbar(p, ax=ax)
        ax.set_title(title)
    fig.savefig(D / "figure_2.png", dpi=150)
    with (D / "relevance_and_response.json").open("x") as f:
        json.dump(results, f, indent=2, allow_nan=False)


def stratified_transport():
    """Describe linked changes on fixed original regional/physical classes."""
    import json
    from pathlib import Path

    import numpy as np
    import xarray as xr

    from ssta_model.analysis.modern_circulation import (
        domains,
        quantiles,
        weighted_stats,
    )
    from ssta_model.data.preview import aggregate, block_layout

    root = Path.cwd()
    out = root / "runs/scientific_analysis/v04m_fixed_layer_depth_audit"
    result = {}
    for hemi in ["north", "south"]:
        with xr.open_dataset(
            out / "linked_v2" / f"{hemi}_linked_diagnostic_maps.nc"
        ) as ds:
            d = ds.load()
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{hemi}_coarse.nc"
        ) as ds:
            g = ds.load()
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/supplied_{hemi}_native.nc"
        ) as ds:
            native = ds.load()
        mapping, latitude, longitude, _ = block_layout(
            native.latitude, native.longitude, 2
        )
        np.testing.assert_array_equal(latitude, g.latitude)
        np.testing.assert_array_equal(longitude, g.longitude)
        speed = aggregate(
            np.hypot(native.u_geo, native.v_geo),
            native.area.values,
            mapping,
            g.H.shape,
            native.active.values == 1,
        )
        core = g.core.values == 1
        area = g.area.values
        depth = g.H.values
        groups = domains(g.latitude.values, g.longitude.values)
        groups.update(
            {
                "original_shallow": depth < 50,
                "original_intermediate": (depth >= 50) & (depth < 150),
                "original_deep": depth >= 150,
                "actual_artificial_boundary_adjacent": g.boundary_adjacent.values == 1,
                "original_high_current_decile": speed
                >= quantiles(speed[core], area[core], [0.9])[0],
                "original_rapid_obduction_decile": g["lambda"].values
                >= quantiles(g["lambda"].values[core], area[core], [0.9])[0],
            }
        )
        rows = {}
        before = d.bilinear_divergence.values
        after = d.containing_divergence.values
        for name, mask in groups.items():
            use = mask & core
            if not use.any():
                continue
            changed = use & (np.sign(before) != np.sign(after))
            rows[name] = {
                "area_m2": float(area[use].sum()),
                "sign_change_area_fraction": float(
                    area[changed].sum() / area[use].sum()
                ),
                "original_up_Sv": float(np.maximum(before[use], 0).sum() / 1e6),
                "alternative_up_Sv": float(np.maximum(after[use], 0).sum() / 1e6),
                "original_down_Sv": float(np.maximum(-before[use], 0).sum() / 1e6),
                "alternative_down_Sv": float(np.maximum(-after[use], 0).sum() / 1e6),
            }
            for key in ["H", "east", "south", "divergence", "lambda", "CFL_rate_s_1"]:
                rows[name][key + "_difference"] = weighted_stats(
                    d["containing_" + key].values - d["bilinear_" + key].values,
                    area,
                    use,
                )
        result[hemi] = rows
    with (out / "stratified_linked_transport_v1.json").open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
