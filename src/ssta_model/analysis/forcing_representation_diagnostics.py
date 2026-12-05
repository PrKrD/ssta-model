"""Compact common-footprint, spectral and saved-response evidence for V04-E."""

import numpy as np
import xarray as xr
from scipy.linalg import eigh

from ssta_model.analysis import variability as stat
from ssta_model.analysis.forcing_representation import (
    band_masks,
    monthly_spectra,
    slab_gain,
    transform_power,
)
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.subsurface_anomaly import covariance, local_correlation
from ssta_model.analysis.unreconstructed_response import coherence
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.effective_surface_exchange import masks_for


def average(values, area):
    good = np.isfinite(values)
    return float(np.average(values[good], weights=area[good])) if good.any() else None


def compact_stats(x, area, groups):
    centred = x - x.mean(0)
    variance = np.var(x, 0)
    local_acf, _ = stat.acf(x)
    result = {}
    for group, u in groups.items():
        if not u.any():
            continue
        a = area[u] / area[u].sum()
        regional = x[:, u] @ a
        row = {
            "area_mean_local_variance": float(variance[u] @ a),
            "mean_local_standard_deviation": float(np.sqrt(variance[u]) @ a),
            "signed_mean": float(regional.mean()),
            "regional_mean_variance": float(np.var(regional)),
            "mean_local_ACF": [average(v[u], area[u]) for v in local_acf],
            "regional_mean_ACF": stat.acf(regional)[0][:, 0],
            "samples": len(x),
        }
        if group in REGION_NAMES:
            z = centred[:, u] * np.sqrt(a)
            g = z @ z.T / len(x)
            eigen = eigh(
                g, subset_by_index=(max(0, len(x) - 5), len(x) - 1), eigvals_only=True
            )[::-1]
            row["leading_EOF_energies"] = eigen
            row["leading_EOF_fractions"] = eigen / np.trace(g)
        result[group] = row
    return result


def predicted_common(contexts, trial, rep, rows, full_target):
    from ssta_model.atmospheric_representation import factors_for

    output = np.zeros((2, len(rows), full_target.shape[2]))
    for ctx in contexts.values():
        left, right = factors_for(ctx, trial, rep)
        u = ctx["obsrows"]
        for ch in range(2):
            output[ch][:, u] = left[rows] @ (right @ full_target[ch][:, u])
    return output


def common_assessment(root, contexts, cells, area, groups, lat, lon, depth, op, geom):
    from ssta_model.atmospheric_representation import DESTINATION, REPS

    out = root / DESTINATION
    months = contexts["north"]["months"]
    full = np.zeros((2, 574, len(cells)))
    for ctx in contexts.values():
        full[:, :, ctx["obsrows"]] = ctx["common"]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04b_prescribed_subsurface/model_grid_subsurface_source.nc"
    ) as d:
        volume = geom["area"] * geom["depth"]
        source = np.divide(
            d.incoming_anomaly_transport.values * 86400,
            volume,
            out=np.zeros((60, len(volume))),
            where=geom["active"],
        )
        subsurface = (op @ source.T).T
    overlap = stat.calendar_window(months, "2008-02", 60)
    old = read(
        root
        / "runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing/forcing_diagnostics.json"
    )
    for component, label in [(0, "turbulent"), (1, "Ekman"), (None, "combined")]:
        x = full.sum(0) if component is None else full[component]
        actual = float(np.average(np.var(x[overlap], 0), weights=area))
        expected = old["representations"][f"target / {label}"]["regions"]["Global"][
            "area_mean_local_variance_K2"
        ]
        np.testing.assert_allclose(actual, expected, rtol=3e-11, atol=1e-17)
    metrics, maps, target_structure = {}, {}, {}
    for trial in ["full", *map(str, range(5)), "overlap"]:
        selected = "full" if trial == "overlap" else trial
        f = contexts["north"]["fits"][selected]
        rows = overlap if trial == "overlap" else f["test"]
        target = np.stack([f["climate"][rows] @ v for v in full])
        target_stats = {
            label: compact_stats(target.sum(0) if i == 2 else target[i], area, groups)
            for i, label in enumerate(["turbulent", "Ekman", "combined"])
        }
        target_structure[trial] = {
            label: coherence(root, target.sum(0) if i == 2 else target[i], area, groups)
            for i, label in enumerate(["turbulent", "Ekman", "combined"])
        }
        for rep in REPS:
            prediction = predicted_common(contexts, selected, rep, rows, full)
            residual = target - prediction
            entry = {
                "sample_dates": months[rows].astype(str),
                "target": target_stats,
                "prediction": {},
                "residual": {},
                "moments": {},
                "coherence": {},
                "turbulent_Ekman_covariance": {},
            }
            for i, label in enumerate(["turbulent", "Ekman", "combined"]):
                t, p, r = (
                    v.sum(0) if i == 2 else v[i] for v in [target, prediction, residual]
                )
                entry["prediction"][label] = compact_stats(p, area, groups)
                entry["residual"][label] = compact_stats(r, area, groups)
                entry["moments"][label] = {
                    g: {
                        "MSE": float(
                            np.average(
                                np.mean((p[:, u] - t[:, u]) ** 2, 0), weights=area[u]
                            )
                        ),
                        "bias": float(
                            np.average((p[:, u] - t[:, u]).mean(0), weights=area[u])
                        ),
                        "signed_prediction_residual_covariance": float(
                            np.average(covariance(p[:, u], r[:, u]), weights=area[u])
                        ),
                    }
                    for g, u in groups.items()
                    if u.any()
                }
                entry["coherence"][label] = {
                    name: coherence(root, x, area, groups)
                    for name, x in [("prediction", p), ("residual", r)]
                }
                if trial == "overlap":
                    entry["moments"][label][
                        "unchanged_subsurface_source_covariance"
                    ] = {
                        g: {
                            "prediction": float(
                                np.average(
                                    covariance(p[:, u], subsurface[:, u]),
                                    weights=area[u],
                                )
                            ),
                            "target": float(
                                np.average(
                                    covariance(t[:, u], subsurface[:, u]),
                                    weights=area[u],
                                )
                            ),
                            "residual": float(
                                np.average(
                                    covariance(r[:, u], subsurface[:, u]),
                                    weights=area[u],
                                )
                            ),
                        }
                        for g, u in groups.items()
                        if u.any()
                    }
                    if rep == "P":
                        np.testing.assert_allclose(
                            entry["prediction"][label]["Global"][
                                "area_mean_local_variance"
                            ],
                            old["representations"][f"reconstructed / {label}"][
                                "regions"
                            ]["Global"]["area_mean_local_variance_K2"],
                            atol=1e-17,
                            rtol=5e-11,
                        )
                if i == 2:
                    maps[f"{trial}_{rep}_MSE"] = np.mean((p - t) ** 2, 0)
                    maps[f"{trial}_{rep}_variance"] = np.var(p, 0)
            for kind, x in [
                ("target", target),
                ("prediction", prediction),
                ("residual", residual),
            ]:
                entry["turbulent_Ekman_covariance"][kind] = {
                    g: float(
                        np.average(covariance(x[0][:, u], x[1][:, u]), weights=area[u])
                    )
                    for g, u in groups.items()
                    if u.any()
                }
            metrics[f"{trial} / {rep}"] = entry
            print("V04-E common diagnostics", trial, rep, flush=True)
        # Save each completed trial separately; no full reconstructed fields.
        save(
            out / f"common_{trial}_metrics.json",
            {k: v for k, v in metrics.items() if k.startswith(trial + " / ")},
        )
        metrics = {}
    # Target spatial coherence is independent of representation and not duplicated.
    save(out / "target_common_structure.json", target_structure)
    names = list(maps)
    write_dataset(
        xr.Dataset(
            {"diagnostics": (("metric", "cell"), np.stack([maps[n] for n in names]))},
            coords={
                "metric": names,
                "cell": cells,
                "latitude": ("cell", lat),
                "longitude": ("cell", lon),
            },
            attrs={
                "MSE_units": "K2 day-2",
                "variance_units": "K2 day-2",
                "support": "Original O02 physical-volume operator, same finite footprint support; no cube retained",
            },
        ),
        out / "common_diagnostic_maps.nc",
    )
    save(
        out / "V04D_period_verification.json",
        {
            "passed": True,
            "same_saved_target_and_pressure_statistics": True,
            "months": months[overlap].astype(str),
            "subsurface_source_overlap_months": 60,
            "no_new_Argo_extraction": True,
        },
    )


def coefficient_relationships(root, contexts):
    from ssta_model.atmospheric_representation import DESTINATION

    result = {}
    for h, ctx in contexts.items():
        months = ctx["months"]
        for trial, f in ctx["fits"].items():
            pc = f["P"][0]
            r = f["PR"][0]
            for sample, selected in [("training", f["train"]), ("heldout", f["test"])]:
                selected_mask = np.zeros(len(months), bool)
                selected_mask[selected] = True
                for lag in [0, 1, 3, 6, 12]:
                    targets = [
                        i
                        for i in range(lag, len(months))
                        if selected_mask[i - lag : i + 1].all()
                    ]
                    a = pc[np.array(targets) - lag]
                    b = r[targets]
                    aa, bb = a - a.mean(0), b - b.mean(0)
                    cov = aa.T @ bb / len(a)
                    den = np.sqrt(np.var(a, 0)[:, None] * np.var(b, 0)[None])
                    corr = np.divide(
                        cov, den, out=np.full_like(cov, np.nan), where=den > 0
                    )
                    result[f"{h} / {trial} / {sample} / lag{lag}"] = {
                        "pairs": len(a),
                        "signed_covariance_dimensionless_times_K_day": cov,
                        "signed_correlation": corr,
                        "max_absolute_correlation": float(np.nanmax(abs(corr))),
                        "mean_absolute_correlation": float(np.nanmean(abs(corr))),
                        "qualification": "Positive lag: pressure leads projected residual coordinate. No pairs cross a withheld gap; current training orthogonality is not independence at lags/heldout dates.",
                    }
    save(root / DESTINATION / "pressure_residual_coordinate_relationships.json", result)


def spectral_assessment(root, contexts, geom):
    """Stream FFTs from exact temporal factors; never save forcing cubes."""
    from ssta_model.atmospheric_representation import DESTINATION, REPS

    names = ["target", "P", "unresolved", *[n for n in REPS if n != "P"]]
    n = 574
    frequency = np.fft.rfftfreq(n, d=1 / 12)
    nf = len(frequency)
    native_groups = masks_for(geom["lat"], geom["lon"], geom["depth"])
    groups = list(native_groups)
    denominator = np.array(
        [geom["area"][u & geom["active"]].sum() for u in native_groups.values()]
    )
    nr, ng = len(names), len(groups)
    local = np.zeros((nr, 4, ng, nf))
    regional_fft = np.zeros((nr, 2, ng, nf), complex)
    response = np.zeros((nr, 2, 4, ng, nf))
    response_fft = np.zeros((nr, 2, 2, ng, nf), complex)
    p_r_local = np.zeros((3, ng, nf))
    p_r_response = np.zeros((2, 3, ng, nf))
    maximum_direct_fft_error = 0.0
    for h, ctx in contexts.items():
        fits = ctx["fits"]["full"]
        fft_left = {
            k: np.fft.rfft(pair[0] - pair[0].mean(0), axis=0)
            for k, pair in fits.items()
            if k in ["P", "PR", "F", "flux"]
        }
        for start in range(0, len(ctx["ids"]), 4096):
            sl = slice(start, start + 4096)
            y = ctx["y"][:, :, sl]
            _, _, raw, mult = monthly_spectra(y)
            pattern = {
                k: np.stack([pair[1] @ x for x in y])
                for k, pair in fits.items()
                if k in ["P", "PR", "F", "flux"]
            }
            p = np.stack([fft_left["P"] @ v for v in pattern["P"]])
            unresolved = raw - p
            gain = [
                slab_gain(frequency, ctx["response_depth"][sl]),
                slab_gain(
                    frequency, ctx["response_depth"][sl], ctx["response_exchange"][sl]
                ),
            ]
            # Signed P/unresolved cross power is retained, not assumed zero
            # frequency-by-frequency or after a thermal filter.
            paircross = (
                np.stack(
                    [
                        (p[0] * unresolved[0].conj()).real,
                        (p[1] * unresolved[1].conj()).real,
                        ((p[0] + p[1]) * (unresolved[0] + unresolved[1]).conj()).real,
                    ]
                )
                * mult[None, :, None]
            )
            for gi, group in enumerate(groups):
                use = ctx["groups"][group][sl]
                if not use.any():
                    continue
                w = ctx["area"][sl][use] / denominator[gi]
                p_r_local[:, gi] += np.einsum("cfi,i->cf", paircross[:, :, use], w)
                for j, gg in enumerate(gain):
                    p_r_response[j, :, gi] += np.einsum(
                        "cfi,fi,i->cf", paircross[:, :, use], abs(gg[:, use]) ** 2, w
                    )
            for ri, name in enumerate(names):
                if name == "target":
                    transform = raw
                elif name == "P":
                    transform = p
                elif name == "unresolved":
                    transform = unresolved
                else:
                    key = (
                        "PR"
                        if name.startswith("PR")
                        else "flux"
                        if name.endswith("_flux")
                        else "F"
                    )
                    rank = int(name[2:] if key == "PR" else name[1:].split("_")[0])
                    transform = np.stack(
                        [fft_left[key][:, :rank] @ v[:rank] for v in pattern[key]]
                    )
                    if key == "PR":
                        transform += p
                power, _ = transform_power(transform, n)
                if name not in ["target", "unresolved"]:
                    # Independent direct time reconstruction at three retained
                    # cells per tile checks the low-rank FFT optimization.
                    if name == "P":
                        time = np.stack([fits["P"][0] @ v[:, :3] for v in pattern["P"]])
                    else:
                        time = np.stack(
                            [
                                fits[key][0][:, :rank] @ v[:rank, :3]
                                for v in pattern[key]
                            ]
                        )
                        if key == "PR":
                            time += np.stack(
                                [fits["P"][0] @ v[:, :3] for v in pattern["P"]]
                            )
                    _, direct, _, _ = monthly_spectra(time)
                    maximum_direct_fft_error = max(
                        maximum_direct_fft_error,
                        float(abs(power[:, :, :3] - direct).max()),
                    )
                    np.testing.assert_allclose(
                        power[:, :, :3], direct, atol=2e-15, rtol=4e-10
                    )
                for gi, group in enumerate(groups):
                    use = ctx["groups"][group][sl]
                    if not use.any():
                        continue
                    w = ctx["area"][sl][use] / denominator[gi]
                    local[ri, :, gi] += np.einsum("cfi,i->cf", power[:, :, use], w)
                    regional_fft[ri, :, gi] += np.einsum(
                        "cfi,i->cf", transform[:, :, use], w
                    )
                    for j, gg in enumerate(gain):
                        response[ri, j, :, gi] += np.einsum(
                            "cfi,fi,i->cf", power[:, :, use], abs(gg[:, use]) ** 2, w
                        )
                        response_fft[ri, j, :, gi] += np.einsum(
                            "cfi,fi,i->cf", transform[:, :, use], gg[:, use], w
                        )
            print("V04-E spectra", h, start, flush=True)
    regional = np.zeros_like(local)
    regional_response = np.zeros_like(response)
    p_r_regional = np.zeros_like(p_r_local)
    p_r_regional_response = np.zeros_like(p_r_response)
    for ri in range(nr):
        for gi in range(ng):
            regional[ri, :, gi] = transform_power(regional_fft[ri, :, gi, :, None], n)[
                0
            ][:, :, 0]
            for j in range(2):
                regional_response[ri, j, :, gi] = transform_power(
                    response_fft[ri, j, :, gi, :, None], n
                )[0][:, :, 0]
    pi, ui = names.index("P"), names.index("unresolved")
    for gi in range(ng):
        for scope, ff, out in [
            ("forcing", regional_fft, p_r_regional),
            ("surface", response_fft[:, 0], p_r_regional_response[0]),
            ("surface_plus_exchange", response_fft[:, 1], p_r_regional_response[1]),
        ]:
            a, b = ff[pi, :, gi], ff[ui, :, gi]
            _, mult = transform_power(a[:, :, None], n)
            out[:, gi] = (
                np.stack(
                    [
                        (a[0] * b[0].conj()).real,
                        (a[1] * b[1].conj()).real,
                        ((a[0] + a[1]) * (b[0] + b[1]).conj()).real,
                    ]
                )
                * mult
            )
    # Spectral P+unresolved identity, preserving signed cross spectra.
    for spectrum, cross in [(local, p_r_local), (regional, p_r_regional)]:
        for j, k in enumerate([0, 1, 3]):
            np.testing.assert_allclose(
                spectrum[0, k],
                spectrum[pi, k] + spectrum[ui, k] + 2 * cross[j],
                atol=2e-15,
                rtol=3e-10,
            )
    for spectrum, cross in [
        (response, p_r_response),
        (regional_response, p_r_regional_response),
    ]:
        for j, k in enumerate([0, 1, 3]):
            np.testing.assert_allclose(
                spectrum[0, :, k],
                spectrum[pi, :, k] + spectrum[ui, :, k] + 2 * cross[:, j],
                atol=2e-11,
                rtol=3e-10,
            )
    native = read(root / DESTINATION / "computational_grid_metrics.json")
    delta = 12 / n
    max_parseval = 0.0
    for ri, name in enumerate(names):
        for gi, group in enumerate(groups):
            for j, label in enumerate(["turbulent", "Ekman", "combined"]):
                row = native[
                    f"full / {name if name in REPS else 'P'} / {label} / {group}"
                ]
                expected = (
                    row["target_variance"]
                    if name == "target"
                    else row["residual_variance"]
                    if name == "unresolved"
                    else row["reconstructed_variance"]
                )
                actual = float(local[ri, [0, 1, 3][j], gi].sum() * delta)
                max_parseval = max(max_parseval, abs(actual - expected))
                np.testing.assert_allclose(actual, expected, atol=1e-17, rtol=3e-10)
    out = root / DESTINATION
    ds = xr.Dataset(
        {
            "forcing_PSD": (
                ("representation", "scope", "component", "group", "frequency"),
                np.stack([local, regional], 1),
            ),
            "local_slab_temperature_PSD": (
                (
                    "representation",
                    "scope",
                    "relaxation",
                    "component",
                    "group",
                    "frequency",
                ),
                np.stack([response, regional_response], 1),
            ),
            "P_unresolved_cross_PSD": (
                ("scope", "source_component", "group", "frequency"),
                np.stack([p_r_local, p_r_regional]),
            ),
            "slab_P_unresolved_cross_PSD": (
                ("scope", "relaxation", "source_component", "group", "frequency"),
                np.stack([p_r_response, p_r_regional_response]),
            ),
        },
        coords={
            "representation": names,
            "scope": ["area_mean_local", "regional_mean"],
            "component": [
                "turbulent",
                "Ekman",
                "signed_turbulent_Ekman_cross",
                "combined",
            ],
            "source_component": ["turbulent", "Ekman", "combined"],
            "group": groups,
            "frequency": frequency,
            "relaxation": ["surface_only", "surface_plus_obduction"],
        },
        attrs={
            "forcing_PSD_units": "(K/day)^2 per(cycles/year)",
            "local_slab_temperature_PSD_units": "K2 per(cycles/year)",
            "frequency_units": "cycles/year;12 samples/year;365.25days/year converts angular frequency to radians/day",
            "method": "Exact one-sided boxcar periodogram, temporal-mean removal only, no linear detrending. Full contiguous574-month record; no concatenated held-out series.",
            "cross_spectrum": "Signed real cross power; combined=turbulent+Ekman+2*cross. P/unresolved cross power also explicitly retained.",
            "response_qualification": "Local continuous sinusoidal response only, excluding horizontal transport/diffusion/boundaries and incoming subsurface covariance. Regional means include the complex local transfer before aggregation. Not a simulation or D0/D1 variance prediction.",
            "polar_response": "Original shared thermal cap: effective cap H=V/A and volume-weighted lambda for response only; physical H and geometry unchanged.",
        },
    )
    write_dataset(ds, out / "frequency_response.nc")
    bands = {}
    for band, use in band_masks(frequency).items():
        bands[band] = {
            "bins": int(use.sum()),
            "frequency_values": frequency[use],
            "forcing_variance": np.sum(
                np.stack([local, regional], 1)[..., use], axis=-1
            )
            * delta
            if use.any()
            else None,
            "slab_temperature_variance": np.sum(
                np.stack([response, regional_response], 1)[..., use], axis=-1
            )
            * delta
            if use.any()
            else None,
            "P_unresolved_covariance": np.sum(
                np.stack([p_r_local, p_r_regional])[..., use], axis=-1
            )
            * delta
            if use.any()
            else None,
        }
    save(
        out / "frequency_bands.json",
        {
            "representations": names,
            "groups": groups,
            "scopes": ["area_mean_local", "regional_mean"],
            "components": [
                "turbulent",
                "Ekman",
                "signed_turbulent_Ekman_cross",
                "combined",
            ],
            "relaxation": ["surface_only", "surface_plus_obduction"],
            "bands": bands,
            "long_period_qualification": "47.833years; very few long-frequency realizations, nonstationarity and leakage possible; no robust interdecadal inference",
            "max_native_Parseval_difference_K2_day2": max_parseval,
            "max_direct_time_vs_factor_FFT_PSD_difference": maximum_direct_fft_error,
        },
    )


def dynamics(root):
    """Saved response differences and covariance identities; no model integration."""
    from ssta_model.analysis.unreconstructed_response import (
        common_geometry,
        load_states,
    )
    from ssta_model.atmospheric_representation import DESTINATION, PRIOR

    out = root / DESTINATION
    geom, cells, area, groups, weights, _ = common_geometry(root)
    b = "runs/scientific_analysis/v04b_prescribed_subsurface"
    records = {}
    for name, folder in [
        ("B0", b),
        ("B1", b),
        ("D0", PRIOR),
        ("D1", PRIOR),
        ("D_control", PRIOR),
    ]:
        with xr.open_dataset(
            root / folder / "response" / f"{name}_common_grid.nc"
        ) as d:
            np.testing.assert_array_equal(d.cell.values, cells)
            records[name] = d.temperature_anomaly.values
    full, _ = load_states(root, b, "control", geom)
    records["B_control"] = stat.aggregate_model(weights, full, geom["active"])[1:]
    del full
    increments = {
        "D0_minus_B0": records["D0"] - records["B0"],
        "B1_minus_B0": records["B1"] - records["B0"],
        "D1_minus_D0": records["D1"] - records["D0"],
    }
    interaction = increments["D1_minus_D0"] - increments["B1_minus_B0"]
    rows = {}
    for label, reference, delta in [
        ("D0_minus_B0", "B0", increments["D0_minus_B0"]),
        ("B1_minus_B0", "B0", increments["B1_minus_B0"]),
        ("D1_minus_D0", "D0", increments["D1_minus_D0"]),
    ]:
        rows[label] = {}
        for group, u in groups.items():
            if not u.any():
                continue
            a = area[u] / area[u].sum()
            x = records[reference][:, u]
            v = delta[:, u]
            base_var = float(np.var(x, 0) @ a)
            inc_var = float(np.var(v, 0) @ a)
            cross = float(covariance(x, v) @ a)
            total = float(np.var(x + v, 0) @ a)
            np.testing.assert_allclose(
                total, base_var + inc_var + 2 * cross, atol=1e-14, rtol=3e-12
            )
            rows[label][group] = {
                "reference_variance_K2": base_var,
                "increment_variance_K2": inc_var,
                "signed_covariance_reference_increment_K2": cross,
                "resulting_variance_K2": total,
                "RMS_increment_K": float(np.sqrt(np.mean(v * v, 0) @ a)),
                "regional_mean_increment_variance_K2": float(np.var(v @ a)),
                "local_increment_ACF": [average(r, area[u]) for r in stat.acf(v)[0]],
            }
    change = {}
    for group, u in groups.items():
        if not u.any():
            continue
        a = area[u] / area[u].sum()
        x, y = increments["B1_minus_B0"][:, u], increments["D1_minus_D0"][:, u]
        diff = interaction[:, u]
        rms = float(np.sqrt(np.mean(diff * diff, 0) @ a))
        change[group] = {
            "RMS_difference_between_subsurface_response_fields_K": rms,
            "RMS_relative_to_B_subsurface_response": rms
            / float(np.sqrt(np.mean(x * x, 0) @ a)),
            "maximum_absolute_response_difference_K": float(abs(diff).max()),
            "mean_local_response_correlation": average(
                local_correlation(x, y), area[u]
            ),
            "B_subsurface_response_variance_K2": float(np.var(x, 0) @ a),
            "D_subsurface_response_variance_K2": float(np.var(y, 0) @ a),
            "response_variance_difference_K2": float((np.var(y, 0) - np.var(x, 0)) @ a),
            "twice_covariance_difference_K2": 2
            * (
                rows["D1_minus_D0"][group]["signed_covariance_reference_increment_K2"]
                - rows["B1_minus_B0"][group]["signed_covariance_reference_increment_K2"]
            ),
            "variance_interaction_K2": float((np.var(y, 0) - np.var(x, 0)) @ a)
            + 2
            * (
                rows["D1_minus_D0"][group]["signed_covariance_reference_increment_K2"]
                - rows["B1_minus_B0"][group]["signed_covariance_reference_increment_K2"]
            ),
        }
    spectra = {}
    for name, x in {
        **records,
        **increments,
        "subsurface_response_change": interaction,
    }.items():
        f, p, fft, mult = monthly_spectra(np.stack([x, np.zeros_like(x)]))
        spectra[name] = {}
        for group, u in groups.items():
            if not u.any():
                continue
            a = area[u] / area[u].sum()
            local = p[0, :, u].T @ a
            regional = abs(fft[0, :, u].T @ a) ** 2 * mult
            spectra[name][group] = {
                "frequency_cycles_year": f,
                "local_PSD_K2_per_cycles_year": local,
                "regional_PSD_K2_per_cycles_year": regional,
                "bands": {
                    band: {
                        "bins": int(use.sum()),
                        "local_variance_K2": float(local[use].sum() * 12 / 60)
                        if use.any()
                        else None,
                        "regional_variance_K2": float(regional[use].sum() * 12 / 60)
                        if use.any()
                        else None,
                    }
                    for band, use in band_masks(f).items()
                },
                "qualification": "60 months, only subannual and1–5year scales resolved. Empty7yr+ band is unresolved; no decadal/interdecadal inference.",
            }
    q = read(root / PRIOR / "response/quadratic_budgets.json")
    budget = {
        name: {
            group: q[name]["cumulative_K2"][f"common / zero / area / {group}"]
            for group in ["Global", "H_lt50", "H_50_150", "H_ge150"]
        }
        for name in ["B0", "B1", "D0", "D1"]
    }
    save(
        out / "saved_dynamical_response_diagnosis.json",
        {
            "variance_covariance_identities": rows,
            "subsurface_response_field_change": change,
            "short_record_spectra": spectra,
            "actual_integrated_quadratic_allocations_K2": budget,
            "physical_ledgers_reference": str(
                root / PRIOR / "response/integrated_physical_ledgers.json"
            ),
            "interpretation": "Finite variance interaction can be dominated by covariance even when actual response fields change little. Nonlinear transport limiter prevents an assumption of exact superposition. Existing actual increments/budgets are reused, not snapshot tendencies. No causal attribution to one deep-H mechanism.",
        },
    )


def figures(root):
    """Three compact families, derived only from retained offline statistics."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ssta_model.atmospheric_representation import DESTINATION, REPS

    out = root / DESTINATION
    base = out / "figures"
    base.mkdir(exist_ok=False)
    choice = read(out / "candidate_selection.json")["choice"]
    selected = "P" if choice == "none" else choice
    full = read(out / "common_full_metrics.json")
    folds = [read(out / f"common_{i}_metrics.json") for i in range(5)]
    counts = np.array([120, 120, 120, 108, 106])
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    x = np.arange(len(REPS))
    for component in ["turbulent", "Ekman", "combined"]:
        retention = [
            full[f"full / {r}"]["prediction"][component]["Global"][
                "area_mean_local_variance"
            ]
            / full[f"full / {r}"]["target"][component]["Global"][
                "area_mean_local_variance"
            ]
            for r in REPS
        ]
        axes[0, 0].plot(x, retention, "o-", label=component)
    axes[0, 0].set(
        ylabel="Retained local variance / target", title="Full-record common footprints"
    )
    axes[0, 0].legend(fontsize=7)
    for i, d in enumerate(folds):
        mse = [d[f"{i} / {r}"]["moments"]["combined"]["Global"]["MSE"] for r in REPS]
        axes[0, 1].plot(x, np.array(mse) / mse[0], "o-", label=str(i + 1))
    axes[0, 1].set(
        ylabel="Combined held-out MSE / P MSE",
        title="Spatial capacity; observed heating projected",
    )
    axes[0, 1].legend(title="Fold", fontsize=7)
    for kind in ["target", "prediction", "residual"]:
        values = [
            full[f"full / {r}"][kind]["combined"]["Global"]["leading_EOF_fractions"][0]
            for r in REPS
        ]
        axes[1, 0].plot(x, values, "o-", label=kind)
    axes[1, 0].set(
        ylabel="Leading EOF fraction", title="Combined forcing spatial concentration"
    )
    axes[1, 0].legend(fontsize=7)
    for ax in [axes[0, 0], axes[0, 1], axes[1, 0]]:
        ax.set_xticks(x, REPS, rotation=40, ha="right")
    with xr.open_dataset(out / "common_diagnostic_maps.nc") as d:
        z = np.sqrt(d.diagnostics.sel(metric=f"full_{selected}_MSE").values)
        sc = axes[1, 1].scatter(
            d.longitude.values,
            d.latitude.values,
            c=z,
            s=2,
            vmin=0,
            vmax=float(np.quantile(z, 0.99)),
            rasterized=True,
        )
    fig.colorbar(sc, ax=axes[1, 1], label="Combined residual RMS (K/day)")
    axes[1, 1].set(
        title=f"{selected}: original common footprints",
        xlabel="Longitude",
        ylabel="Latitude",
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(base / f"figure_1.{ext}", dpi=150)
    plt.close(fig)

    frequency_figure(out, selected, "figure_2")

    response = read(out / "saved_dynamical_response_diagnosis.json")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    names = ["B0", "B1", "D0", "D1", "B_control", "D_control"]
    for ax, group in zip(axes[0], ["Global", "H_ge150"]):
        local, regional = [], []
        for name in names:
            row = response["short_record_spectra"][name][group]
            local.append(np.sum(row["local_PSD_K2_per_cycles_year"]) * 12 / 60)
            regional.append(np.sum(row["regional_PSD_K2_per_cycles_year"]) * 12 / 60)
        xx = np.arange(len(names))
        ax.bar(xx - 0.18, local, 0.36, label="Mean local variance")
        ax.bar(xx + 0.18, regional, 0.36, label="Regional-mean variance")
        ax.set_xticks(xx, names, rotation=30)
        ax.set(title=group, ylabel="Temperature variance (K²)")
        ax.legend(fontsize=7)
    group_names = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    change = response["subsurface_response_field_change"]
    xx = np.arange(4)
    axes[1, 0].bar(
        xx - 0.18,
        [change[g]["response_variance_difference_K2"] for g in group_names],
        0.36,
        label="Change in response variance",
    )
    axes[1, 0].bar(
        xx + 0.18,
        [change[g]["twice_covariance_difference_K2"] for g in group_names],
        0.36,
        label="Twice covariance change",
    )
    axes[1, 0].set(
        ylabel="Variance interaction contributions (K²)",
        title="Subsurface response interaction",
    )
    axes[1, 0].set_xticks(xx, group_names, rotation=25)
    axes[1, 0].legend(fontsize=7)
    for name in ["B0", "B1", "D0", "D1"]:
        row = response["short_record_spectra"][name]["H_ge150"]
        axes[1, 1].plot(
            row["frequency_cycles_year"][1:],
            row["local_PSD_K2_per_cycles_year"][1:],
            label=name,
        )
    axes[1, 1].set(
        xlabel="Frequency (cycles/year)",
        ylabel="K² per cycles/year",
        title="Deep-H response: only five years",
    )
    axes[1, 1].legend(fontsize=7)
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(base / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {
        "figure_families": 3,
        "candidate": choice,
        "fold_month_counts": counts.tolist(),
    }


def scientific_verification(root):
    """Read retained compact results and independently check moment closure."""
    from ssta_model.atmospheric_representation import DESTINATION

    out = root / DESTINATION
    maximum = 0.0
    records = 0
    for path in out.glob("common_*_metrics.json"):
        for entry in read(path).values():
            for component in ["turbulent", "Ekman", "combined"]:
                for group, moment in entry["moments"][component].items():
                    if group == "unchanged_subsurface_source_covariance":
                        for v in moment.values():
                            np.testing.assert_allclose(
                                v["target"],
                                v["prediction"] + v["residual"],
                                atol=1e-16,
                                rtol=1e-10,
                            )
                        continue
                    vt = entry["target"][component][group]["area_mean_local_variance"]
                    vp = entry["prediction"][component][group][
                        "area_mean_local_variance"
                    ]
                    vr = entry["residual"][component][group]["area_mean_local_variance"]
                    error = abs(
                        vt
                        - vp
                        - vr
                        - 2 * moment["signed_prediction_residual_covariance"]
                    )
                    maximum = max(maximum, error)
                    np.testing.assert_allclose(
                        vt,
                        vp + vr + 2 * moment["signed_prediction_residual_covariance"],
                        atol=1e-16,
                        rtol=1e-10,
                    )
                    records += 1
    for h in ["north", "south"]:
        assert read(out / f"{h}_source_verification.json")["passed"]
        assert read(out / f"{h}_basis_and_pressure_verification.json")["passed"]
    assert read(out / "V04D_period_verification.json")["passed"]
    basis_checks = {}
    from ssta_model.analysis.unreconstructed_response import common_geometry

    geom, _, _, _, _, _ = common_geometry(root)
    for h in ["north", "south"]:
        path = out / f"{h}_recommended_basis.nc"
        if not path.exists():
            continue
        with xr.open_dataset(path) as d:
            ids = d.cell.values
            flux = d.flux_coefficient.values
            coordinate = d.historical_coordinate.values
            assert np.isfinite(flux).all() and np.isfinite(coordinate).all()
            assert coordinate.shape == (574, flux.shape[0])
            factor = 86400 / (1025 * 3990 * geom["depth"][ids])
            tendency = flux * factor
            norm = flux if d.attrs["coordinate_units"] == "W m-2" else tendency
            weighted = (
                norm * np.sqrt(geom["area"][ids] / geom["area"][ids].sum())
            ).reshape(len(norm), -1)
            gram = weighted @ weighted.T
            np.testing.assert_allclose(gram, np.eye(len(gram)), atol=4e-10, rtol=3e-10)
            pole = abs(geom["lat"][ids]) == 90
            if pole.any():
                np.testing.assert_allclose(
                    tendency[:, :, pole],
                    np.broadcast_to(
                        tendency[:, :, pole][:, :, :1], tendency[:, :, pole].shape
                    ),
                    atol=2e-13,
                    rtol=3e-10,
                )
            with np.load(out / f"{h}_full_temporal_factors.npz") as factors:
                key = (
                    "PR"
                    if d.attrs["representation"].startswith("PR")
                    else "flux"
                    if d.attrs["representation"].endswith("_flux")
                    else "F"
                )
                np.testing.assert_array_equal(
                    coordinate, factors[key + "_left"][:, : len(gram)]
                )
            basis_checks[h] = {
                "modes": len(gram),
                "orthogonality_max_error": float(abs(gram - np.eye(len(gram))).max()),
                "finite_full_precision_coefficients_and_coordinates": True,
                "unchanged_polar_thermal_constraint": True,
            }
    spectra = read(out / "frequency_bands.json")
    assert spectra["bands"]["longer_7yr_plus"]["bins"] == 6
    assert read(out / "analysis_complete.json")["new_integrations"] == 0
    return {
        "passed": True,
        "common_variance_covariance_checks": records,
        "max_common_variance_closure_K2_day2": maximum,
        "exact_Gram_and_weighted_orthogonality": True,
        "original_pressure_maps_and_folds_reproduced": True,
        "V04D_sources_reproduced": True,
        "retained_candidate_basis": basis_checks,
        "spectral_Parseval_and_signed_cross_power_checks": True,
        "no_new_dynamical_or_synthetic_runs": True,
    }


def finalize(root):
    from ssta_model.atmospheric_representation import (
        CONFIG,
        DESTINATION,
        REPORT,
        SOURCES,
        archive,
        config,
    )
    from ssta_model.data.prepare import checksum

    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verification; preserve original seal")
    assert read(out / "software_verification.json")["passed"]
    assert (root / REPORT).exists()
    save(out / "scientific_verification.json", scientific_verification(root))
    archive(root, "publication")
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "accepted_offline_assessment": True,
            "decision": read(out / "scientific_decision.json"),
            "candidate": read(out / "candidate_selection.json"),
            "new_integrations": 0,
            "synthetic_realizations": 0,
            "no_default_promotion": True,
            "no_new_atmosphere_only_identification": True,
            "configuration": CONFIG,
        },
    )
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    assert size < config(root)["output"]["maximum_incremental_bytes"]
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {p: checksum(root / p) for p in [*SOURCES, REPORT]},
    )
    return {"sealed": True, "bytes_before_seal": size}


def verify(root):
    import subprocess

    from ssta_model.atmospheric_representation import DESTINATION
    from ssta_model.data.prepare import checksum
    from ssta_model.historical_transport import verify_records

    out = root / DESTINATION
    for name in [
        "preservation_before.json",
        "integrity.json",
        "forcing_inputs.json",
        "external_inputs.json",
    ]:
        verify_records(root, read(out / name))
    for path in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(path.parent, read(path))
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
    assert scientific_verification(root)["passed"]
    return {
        "verified": True,
        "preserved_records": len(read(out / "preservation_before.json")),
        "sealed_records": len(read(out / "integrity.json")),
        "accepted_prior_operator_receipt": before["prior_readonly_verification"],
        "prior_policy": "Freshly hash flattened inherited source/product evidence; reuse accepted original operator checks without rerunning prior science.",
        "globetest_unchanged": True,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }


def frequency_figure(out, selected, stem):
    """Log display omits the numerically zero Nyquist constraint; data unchanged."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    base = out / "figures"
    with xr.open_dataset(out / "frequency_response.nc") as d:
        use = (d.frequency.values > 0) & (d.frequency.values < 6)
        fig, axes = plt.subplots(2, 2, figsize=(11, 8))
        for name in dict.fromkeys(["target", "P", "unresolved", selected]):
            for ax, scope in zip(axes[0], ["area_mean_local", "regional_mean"]):
                y = d.forcing_PSD.sel(
                    representation=name,
                    scope=scope,
                    component="combined",
                    group="Global",
                )
                ax.loglog(d.frequency.values[use], y.values[use], label=name)
            for ax, group in zip(axes[1], ["H_lt50", "H_ge150"]):
                y = d.local_slab_temperature_PSD.sel(
                    representation=name,
                    scope="area_mean_local",
                    relaxation="surface_plus_obduction",
                    component="combined",
                    group=group,
                )
                ax.loglog(d.frequency.values[use], y.values[use], label=name)
        for ax, title in zip(
            axes.flat,
            [
                "Area-mean local forcing",
                "Regional-mean forcing",
                "Shallow H: local illustrative response",
                "Deep H: local illustrative response",
            ],
        ):
            ax.set(title=title, xlabel="Frequency (cycles/year)")
            ax.legend(fontsize=7)
            ax.axvline(1 / 7, color="grey", lw=0.5)
            ax.axvline(1, color="grey", lw=0.5)
        for ax in axes[0]:
            ax.set_ylabel("(K/day)² per cycles/year")
        for ax in axes[1]:
            ax.set_ylabel("K² per cycles/year")
        fig.suptitle(
            "Full contiguous record; slab illustration excludes transport and boundaries"
        )
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(base / f"{stem}.{ext}", dpi=150)
        plt.close(fig)


def frequency_display(root):
    from ssta_model.atmospheric_representation import DESTINATION, archive

    out = root / DESTINATION
    stem = "figure_2_display_revision_1"
    assert not (out / "figures" / (stem + ".png")).exists()
    archive(root, "frequency_display_revision")
    frequency_figure(out, read(out / "candidate_selection.json")["choice"], stem)
    save(
        out / "frequency_display_revision.json",
        {
            "original_render_preserved": True,
            "scientific_spectra_unchanged": True,
            "reason": "Calendar-month anomaly projection makes Nyquist numerically zero, expanding log axes by about30decades. Exclude only that bin from log display; all bins remain in stored PSDs and variance normalization.",
            "figure_family": 2,
        },
    )
    return {"new_render": stem, "no_scientific_processing": True}
