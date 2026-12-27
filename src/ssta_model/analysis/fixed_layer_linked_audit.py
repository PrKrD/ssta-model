"""Bounded offline V04-M diagnostic; no state advancement."""

from ssta_model.physics.masked_advection import WetFaces


def main():
    import json
    from pathlib import Path

    import numpy as np
    import xarray as xr

    from ssta_model.analysis.fixed_layer_depth_audit import depth_comparison
    from ssta_model.analysis.modern_circulation import geometry, weighted_stats
    from ssta_model.data.preview import projected_diffusion
    from ssta_model.physics.masked_advection import MaskedMUSCL
    from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms

    r = Path.cwd()
    o = r / "runs/scientific_analysis/v04m_fixed_layer_depth_audit/linked_v2"
    o.mkdir(exist_ok=False)
    results = {}
    for h in ["north", "south"]:
        with xr.open_dataset(
            r / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as d:
            n = d.load()
        with xr.open_dataset(r / f"data/processed/{h}_surface.nc") as d:
            alt = d.H.values.copy()
        c = xr.Dataset(
            {
                "H": n.H,
                "ocean": n.ocean,
                "model_cell_area": n.area,
                "model_active": n.active,
                "u_Ek": (n.M_total_x - n.M_geo_x) / n.H,
                "v_Ek": (n.M_total_y - n.M_geo_y) / n.H,
            }
        )
        with xr.open_dataset(
            r / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            expected = d.load()
        rows = {}
        fields = {}
        base = None
        base_diffusion = None
        for name in ["bilinear", "containing"]:
            cc = c.copy(deep=True)
            if name == "containing":
                cc["H"] = (n.H.dims, alt)
                cc["u_Ek"] = (n.H.dims, (n.M_total_x - n.M_geo_x).values / alt)
                cc["v_Ek"] = (n.H.dims, (n.M_total_y - n.M_geo_y).values / alt)
            nn, gg = geometry(
                cc, n.u_geo.values, n.v_geo.values, np.arange(len(n.latitude))
            )
            gg["core"] = gg["donor_candidate"]
            if name == "bilinear":
                for k in ["H", "area", "active", "core", "east", "south"]:
                    np.testing.assert_allclose(
                        gg[k], expected[k].values, rtol=3e-13, atol=1e-7, equal_nan=True
                    )
            grid = MaskedMUSCL(
                gg["area"] * gg["H"],
                gg["core"],
                gg["east"],
                gg["south"],
                connectivity=WetFaces(nn["ocean"], gg["native_mapping"]),
            )
            ex = paired_exchange(grid, gg["area"], gg["H"])
            ga, co = temperature_forms(
                grid, np.full(len(grid.volume), 2.0), np.full(len(grid.flux), 2.0), 2.0
            )
            np.testing.assert_allclose(ga, 0, atol=1e-7)
            np.testing.assert_allclose(co, 0, atol=1e-7)
            diffusion = projected_diffusion(nn, gg, 1000.0)
            if base_diffusion is None:
                base_diffusion = diffusion
            else:
                np.testing.assert_array_equal(diffusion.left, base_diffusion.left)
                np.testing.assert_array_equal(diffusion.right, base_diffusion.right)
                diffdiag = {
                    "conductance_relative": weighted_stats(
                        diffusion.conductance / base_diffusion.conductance - 1,
                        np.ones_like(diffusion.conductance),
                        np.ones_like(diffusion.conductance, bool),
                    ),
                    "operator_frobenius_relative": float(
                        np.sqrt(
                            (diffusion.matrix - base_diffusion.matrix).power(2).sum()
                            / base_diffusion.matrix.power(2).sum()
                        )
                    ),
                    "mass_normalized_diagonal_relative": weighted_stats(
                        diffusion.matrix.diagonal()
                        / diffusion.mass
                        / (base_diffusion.matrix.diagonal() / base_diffusion.mass)
                        - 1,
                        diffusion.area,
                        np.ones_like(diffusion.mass, bool),
                    ),
                    "constant_tracer_exchange_max": float(
                        abs(diffusion.exchange(np.ones(len(diffusion.mass)))).max()
                    ),
                }
            rate = np.full(gg["H"].shape, np.nan)
            rate.ravel()[grid.active] = grid.absolute_rate
            rates = {
                "H": gg["H"],
                "area": gg["area"],
                "core": gg["core"],
                "east": gg["east"],
                "south": gg["south"],
                "lambda": ex["lambda"],
                "divergence": ex["divergence_m3_s"],
                "up": ex["up_m3_s"],
                "down": ex["down_m3_s"],
                "CFL_rate_s_1": rate,
            }
            rows[name] = {
                "volume_balance_residual_m3_s": ex["volume_balance_residual_m3_s"],
                "constant_tracer_max_residual_m3_K_s": float(
                    max(abs(ga).max(), abs(co).max())
                ),
                "up_Sv": float(np.nansum(ex["up_m3_s"]) / 1e6),
                "down_Sv": float(np.nansum(ex["down_m3_s"]) / 1e6),
                "maximum_CFL_rate_s_1": float(np.nanmax(rate)),
                "minimum_surface_relaxation_days": float(
                    np.nanmin(
                        1025 * 3990 * gg["H"][gg["active"]] / 16.072239642825945 / 86400
                    )
                ),
            }
            for k in ["H", "east", "south", "lambda", "divergence", "CFL_rate_s_1"]:
                fields[name + "_" + k] = (
                    n.H.dims
                    if rates[k].shape == n.H.shape
                    else ("latitude", "longitude"),
                    rates[k],
                )
            if base is None:
                base = rates
            else:
                common = base["core"] & rates["core"]
                rows["comparison"] = {
                    "core_gained": int((~base["core"] & rates["core"]).sum()),
                    "core_lost": int((base["core"] & ~rates["core"]).sum()),
                    "exchange_sign_changed_area_fraction": float(
                        gg["area"][
                            common
                            & (
                                np.sign(base["divergence"])
                                != np.sign(rates["divergence"])
                            )
                        ].sum()
                        / gg["area"][common].sum()
                    ),
                    "H": depth_comparison(
                        base["H"], rates["H"], gg["area"], gg["active"]
                    ),
                }
                changed = common & (
                    np.sign(base["divergence"]) != np.sign(rates["divergence"])
                )
                rows["comparison"]["diffusion"] = diffdiag
                rows["comparison"]["sign_reversal_magnitude"] = {
                    "original_abs_divergence_m3_s": weighted_stats(
                        abs(base["divergence"]), gg["area"], changed
                    ),
                    "alternative_abs_divergence_m3_s": weighted_stats(
                        abs(rates["divergence"]), gg["area"], changed
                    ),
                    "original_gross_exchange_fraction": float(
                        np.nansum(abs(base["divergence"][changed]))
                        / np.nansum(abs(base["divergence"][common]))
                    ),
                    "alternative_gross_exchange_fraction": float(
                        np.nansum(abs(rates["divergence"][changed]))
                        / np.nansum(abs(rates["divergence"][common]))
                    ),
                    "original_rate_s_1": weighted_stats(
                        abs(base["divergence"]) / (gg["area"] * base["H"]),
                        gg["area"],
                        changed,
                    ),
                }
                for key in ["east", "south", "lambda", "divergence", "CFL_rate_s_1"]:
                    rows["comparison"][key + "_difference"] = weighted_stats(
                        rates[key] - base[key], gg["area"], common
                    )
            print(h, name, "done", flush=True)
        xr.Dataset(
            fields, coords={"latitude": gg["latitude"], "longitude": gg["longitude"]}
        ).to_netcdf(
            o / (h + "_linked_diagnostic_maps.nc"),
            encoding={k: {"zlib": True, "complevel": 4} for k in fields},
        )
        results[h] = rows
    (o / "linked_transport_diagnostic.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
