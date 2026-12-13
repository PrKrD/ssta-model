"""V04-M offline audit entry point; no ocean integration."""


def main():
    import json
    from pathlib import Path

    import xarray as xr

    from ssta_model.analysis.fixed_layer_depth_audit import depth_comparison
    from ssta_model.analysis.modern_circulation import weighted_stats

    r = Path.cwd()
    o = r / "runs/scientific_analysis/v04m_fixed_layer_depth_audit"
    result = {}
    for h in ["north", "south"]:
        with xr.open_dataset(
            r / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as d:
            n = d.load()
        with xr.open_dataset(r / f"data/processed/{h}_surface.nc") as d:
            alt = d.H.values
        a = n.area.values
        H = n.H.values
        use = n.active.values == 1
        rho_cp = 1025 * 3990
        gamma = 16.072239642825945
        result[h] = {"depth": depth_comparison(H, alt, a, use)}
        for name, v in {
            "volume_difference_m3": a * (alt - H),
            "thermal_inertia_difference_J_m2_K": rho_cp * (alt - H),
            "turbulent_and_Ekman_K_s_per_W_m2_difference": 1 / (rho_cp * alt)
            - 1 / (rho_cp * H),
            "surface_rate_difference_s_1": gamma / rho_cp * (1 / alt - 1 / H),
            "surface_timescale_difference_days": rho_cp * (alt - H) / gamma / 86400,
            "geostrophic_integrated_x_difference_m2_s": n.u_geo.values * (alt - H),
            "geostrophic_integrated_y_difference_m2_s": n.v_geo.values * (alt - H),
            "Ekman_u_difference_m_s": (n.M_total_x - n.M_geo_x).values
            * (1 / alt - 1 / H),
            "Ekman_v_difference_m_s": (n.M_total_y - n.M_geo_y).values
            * (1 / alt - 1 / H),
        }.items():
            result[h][name] = weighted_stats(v, a, use)

    # Versioned corrected interpretation of old weight labels. Never rewrite originals.
    def correct(x, path=""):
        if isinstance(x, dict):
            for k in list(x):
                if k == "area_m2" and "original_volume" in path:
                    x["weight_sum_m3"] = x.pop(k)
                elif k == "area_m2" and "conductance_relative" in path:
                    x["face_count_weight_sum"] = x.pop(k)
                else:
                    correct(x[k], path + "/" + k)
        elif isinstance(x, list):
            for v in x:
                correct(v, path)

    linked = json.loads((o / "linked_v2/linked_transport_diagnostic.json").read_text())
    correct(linked)
    for name, value in [
        ("linked_transport_diagnostic_units_v3.json", linked),
        ("physical_metrics_v1.json", result),
    ]:
        with (o / name).open("x") as stream:
            json.dump(value, stream, indent=2, allow_nan=False)
            stream.write("\n")
