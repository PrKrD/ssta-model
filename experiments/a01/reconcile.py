"""A01 read-only audit. Run from repository root without -O; output must be new."""

import ast
import csv
import hashlib
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

start = time.monotonic()
if not __debug__:
    raise RuntimeError("Assertions required")
out = Path("runs/a01") / sys.argv[1]
assert out.parent == Path("runs/a01") and out.name not in (".", "..")
out.mkdir(parents=True, exist_ok=False)
r = Path("runs/scientific_analysis")
b = r / "v04b_prescribed_subsurface"
long_root = r / "v04l_long_historical_reference"
a = long_root / "analysis"
q = r / "v04q3/final"
j2 = r / "v04j2_damping_sensitivity"
w = a / "windows/O02_Feb2008_60"
src = Path("src/ssta_model/analysis/long_reference.py")
grid = r / "o02_statistical_evaluation/common_grid_model.nc"
obs = Path(
    "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
)
wp = r / "o01_argo_fixed_layer_observations/model_volume_weights.npz"
dates = (np.datetime64("2008-02") + np.arange(61)).astype("datetime64[ns]")
eq = np.testing.assert_array_equal
files = {}
seals = {}
report = {"files": files, "comparisons": {}, "summaries": {}, "cache": {}}


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(p, required=True):
    p = Path(p)
    if str(p) not in files:
        assert not any(x.is_symlink() for x in [p, *p.parents])
        h = sha(p)
        refs = {k: v[str(p)] for k, v in seals.items() if str(p) in v}
        files[str(p)] = dict(bytes=p.stat().st_size, sha256=h, checks=refs)
        assert (refs or not required) and all(t == h for t in refs.values()), (
            p,
            h,
            refs,
        )
    return p


def read(p, required=True):
    return json.loads(check(p, required).read_bytes())


def dataset(p):
    d = xr.open_dataset(check(p))
    files[str(p)].update(
        attrs=dict(d.attrs),
        variables={
            k: [list(v.dims), list(v.shape), v.attrs.get("units")]
            for k, v in d.variables.items()
        },
        coordinates={
            k: dict(
                first=str(v.values[0]),
                last=str(v.values[-1]),
                digest=hashlib.sha256(v.values.tobytes()).hexdigest()
                if v.dtype.kind != "O"
                else None,
            )
            for k, v in d.coords.items()
            if v.ndim == 1
        },
    )
    return d


def diff(key, x, y, ids, t=dates[1:]):
    eq(x.shape, y.shape)
    z = np.abs(x - y)
    assert np.isfinite(z).all()
    bad = z > 1e-12
    first = None
    if bad.any():
        i, j = np.argwhere(bad)[0]
        first = [str(t[i]), int(ids[j])]
    report["comparisons"][key] = dict(
        shape=x.shape,
        max=float(z.max()),
        rms=float(np.mean(z * z) ** 0.5),
        over=int(bad.sum()),
        nonzero=int((z > 0).sum()),
        first_over=first,
    )
    assert not bad.any(), key


def run():
    seals["J2"] = read(j2 / "integrity.json", False)
    path = Path("src/ssta_model/analysis/damping_response.py")
    # A01b: inspect the exact sealed publication bytes, not prospective code.
    published_j2 = check(j2 / "execution_sources/completion" / path)
    assert sha(published_j2) == seals["J2"][str(path)]
    check(j2 / "execution_sources/analysis" / path)
    check(
        Path("runs/maintenance/m04_globetest_retirement/completion_receipt.json"), False
    )
    seals["B integrity"] = read(b / "integrity.json", False)
    frozen = read(long_root / "frozen_retained_scientific_inputs.json", False)
    seals["L frozen"] = {
        k.removeprefix("ssta-model/"): v
        for k, v in frozen.items()
        if k.startswith("ssta-model/")
    }
    seals["O02"] = read(grid.parent / "integrity.json", False)
    mask = r / "v03e_transport_boundary_diagnosis/common_support_classification.nc"
    seals["V03E"] = read(mask.parent / "integrity.json", False)
    li = read(long_root / "integrity.json", False)
    seals["L integrity"] = li["files"] | li["exact_publication_files"]
    prod = read(long_root / "production_complete.json")
    assert (
        prod["complete"] and prod["accepted_cases"] == 1916 and prod["intervals"] == 479
    )
    for helper in [
        "analysis/variability.py",
        "analysis/expanded_annual_response.py",
        "analysis/unreconstructed_response.py",
        "effective_surface_exchange.py",
        "statistical_evaluation.py",
        "analysis/prescribed_subsurface_response.py",
    ]:
        check(Path("src/ssta_model") / helper, False)
    qr = read(q / "receipt.json", False)
    seals["Q receipt"] = {str(q / k): v for k, v in qr["files"].items()} | qr["sources"]
    seals["Q inputs"] = read(q / "inputs.json")["files"]
    bseal = b / "integrity.json"
    assert (
        sha(bseal)
        == read(b / "postseal_publication_evidence.json", False)[
            "integrity_manifest_sha256"
        ]
    )
    for label in ("Q inputs", "L frozen"):
        assert seals[label][str(bseal)] == sha(bseal)
    for name in seals["Q inputs"]:
        if name.startswith(str(b) + "/") and name.endswith("/tendencies.nc"):
            check(name)
    check(wp.parent / "native_overlap_geometry.nc")
    for name in seals["L integrity"]:
        if name.startswith(str(long_root / "figures") + "/"):
            check(name)
    seals["L before recovery"] = read(
        long_root / "completed_analysis_before_EOF_recovery.json", False
    )
    for k in qr["sources"]:
        check(k)
    for k in qr["files"]:
        check(q / k)
    published_l = check(long_root / "execution_sources/completion" / src)
    assert sha(published_l) == seals["L integrity"][str(src)]
    for p in (
        Path("configs/v04l_long_historical_reference.toml"),
        b / "definition.json",
        long_root / "completion_receipt.json",
        long_root / "analysis_source_version_accounting.json",
        b / "execution_sources/analysis/configs/v04b_prescribed_subsurface.toml",
    ):
        check(p, False)
    for p in b.glob(
        "execution_sources/*/src/ssta_model/analysis/prescribed_subsurface_response.py"
    ):
        check(p)
    for p in long_root.glob("execution_sources/*/manifest.json"):
        m = read(p, False)
        if str(src) in m:
            seals[str(p)] = {str(p.parent / src): m[str(src)]}
            check(p.parent / src)
            files[str(p.parent / src)]["functions"] = {
                n.name: [n.lineno, hashlib.sha256(ast.dump(n).encode()).hexdigest()]
                for n in ast.parse((p.parent / src).read_text()).body
                if isinstance(n, ast.FunctionDef)
            }
    anchor = sha(long_root / "execution_sources/offline_analysis" / src)
    versions = read(long_root / "observation_product_source_versions.json")["products"]
    seals["L versions"] = {k: v["sha256"] for k, v in versions.items()}
    report["observation_sources"] = versions
    assert len(versions) == 42
    recovery = sha(long_root / "execution_sources/long_EOF_recovery" / src)
    for name, row in versions.items():
        expected = anchor if name in seals["L before recovery"] else recovery
        assert row["actual_analysis_source_sha256"] == expected
    for name in [
        "final_retained_input_verification.json",
        "offline_analysis.log",
        "observation_analysis_recovery.log",
        "figure_draft.py",
    ]:
        check(long_root / name, False)
    check(grid)
    check(obs)
    check(wp)
    for p in sorted(a.glob("*complete.json")):
        m = read(p)
        assert m["complete"]
        seals[p.name] = m["products"]
        for name in m["products"]:
            path = Path(name)
            check(path)
            assert sha(path) == m["products"][name]
            family = path.relative_to(a).parts[0]
            if family not in ("windows", "spectra", "long_windows"):
                continue
            rec = read(path)
            deps = [a / "aggregate_complete.json"]
            if family != "long_windows":
                deps.append(obs)
            if family == "windows":
                deps.append(grid)
            sig = {str(k): files[str(k)]["sha256"] for k in deps}
            sig["analysis_implementation_sha256"] = anchor
            base = hashlib.sha256(json.dumps(sig, sort_keys=True).encode()).hexdigest()
            key = rec["input_signature"]
            assert rec["complete"] and key.startswith(base + "/")
            if family == "windows":
                suffix = (
                    ("/gap/" if path.stem.endswith("_gaps") else "/")
                    + path.parent.name
                    + "/"
                    + path.stem.removesuffix("_gaps")
                )
                assert key == base + suffix
                assert name in versions
            else:
                assert rec["actual_implementation_sha256"] == sha(published_l)
                parts = key.split("/")[1:]
                if family == "long_windows":
                    assert "_".join(parts) == path.stem
                elif parts[0] == "cross":
                    _, label, phase, source, mode = parts
                    assert (
                        label == path.parent.name
                        and path.stem == f"{phase}_{source}_cross_{mode}"
                    )
                else:
                    label, phase, mode = parts
                    assert label == path.parent.name and path.stem == f"{phase}_{mode}"
            report["cache"][name] = [key, rec.get("actual_implementation_sha256")]
    inventory = check(
        Path("runs/maintenance/m03_external_scientific_archival/archive_inventory.csv"),
        False,
    )
    with inventory.open() as f:
        retired = {
            x["original_relative_path"]: x
            for x in csv.DictReader(f)
            if x["original_relative_path"].startswith(str(long_root) + "/")
        }
    assert len(retired) == 3832
    for name, row in retired.items():
        phase, h, month, _ = Path(name).relative_to(long_root).parts
        receipt = long_root / "accepted" / phase / h / (month + ".json")
        assert read(receipt)["files"][name] == row["sha256"]
    report["M03_receipt_matches"] = len(retired)
    assert len(report["cache"]) == 168
    with dataset(grid) as g:
        cells = g.cell.values
        area = g.active_overlap_area.values
        deep = g.H_m.values >= 150
        report["footprints"] = {
            k: g[k].values.tolist()
            for k in ["cell", "latitude", "longitude", "H_m", "active_overlap_area"]
        }
    W = load_npz(wp)[cells].tocsr()
    volume = W.sum(1).A1
    assert np.all(volume > 0)
    with dataset(q / "matched.nc") as d:
        m = d.load()
    eq(m.boundary.values, dates)
    eq(m.month.values, dates[:-1])
    full = m.complete.values.astype(bool)
    ix = m.original_index.values[full]
    eq(cells[ix], m.whole.values)
    eq(m.cell.values[full], m.whole.values)
    eq(full.sum(), 90)
    eq(full, abs(m.coverage.values - 1) < 1e-6)
    with dataset(q / "anomalies.nc"):
        pass
    report["dates"] = list(map(str, dates))
    report["Q_cells"] = m.cell.values.tolist()
    report["complete"] = m.whole.values.tolist()
    report["Q_coordinates"] = {
        k: m[k].values.tolist()
        for k in ("latitude", "longitude", "original_index", "node", "area", "coverage")
    }
    index = read(b / "monthly_state_index.json")
    initial = {}
    for h in ["north", "south"]:
        with dataset(b / f"initial_{h}.nc") as d:
            initial[h] = d.load()
            report[h] = {k: d[k].values.tolist() for k in ("latitude", "longitude")}
    with dataset(obs) as d:
        i = np.searchsorted(
            d.time.values.astype("datetime64[M]"), dates[:-1].astype("datetime64[M]")
        )
        eq(d.time_bounds.values[i], np.column_stack([dates[:-1], dates[1:]]))
        series = {
            "Argo_A": d.theta_prime_candidate.values.reshape(180, -1)[i][:, cells]
        }
    with dataset(a / "common_date_difference_fields.nc") as d:
        eq(d.cell.values, cells)
        eq(d.endpoint_time.values, dates)
        delta = d.load()
    for phase, long, field in [
        ("B0", "L0", "delta_T"),
        ("control", "L_control", "delta_C"),
    ]:
        alias = "B0" if phase == "B0" else "B_control"
        mapped = []
        nodes = []
        means = []
        for n, date in enumerate(dates):
            parts = []
            for h in initial:
                row = index[phase + "_" + h][n]
                p = (
                    b / phase / h / str(dates[n - 1])[:7] / "states.nc"
                    if n
                    else b / f"initial_{h}.nc"
                )
                assert row["path"] == str(p) and np.datetime64(row["time"]) == date
                with dataset(p) as d:
                    for k in ("latitude", "longitude"):
                        eq(d[k].values, initial[h][k].values)
                    v = d.temperature_anomaly
                    if n:
                        eq(d.time.values[-1], date)
                        assert d.month == str(dates[n - 1])[:7] and v.units == "K"
                        parts.append(v.isel(time=-1).values.ravel())
                    else:
                        parts.append(v.values.ravel())
                    if h == "north":
                        block = v.values.reshape(-1, 101520)[:, m.node.values]
                        if n and phase == "B0":
                            times = d.time.values
                            if times[0] != dates[n - 1]:
                                times = np.r_[dates[n - 1], times]
                                block = np.vstack([nodes[-1], block])
                            eq(block[0], nodes[-1])
                            steps = np.diff(times) / np.timedelta64(1, "s")
                            assert (steps > 0).all()
                            means.append(
                                steps @ ((block[:-1] + block[1:]) / 2) / steps.sum()
                            )
                        nodes.append(block[-1])
            x = np.concatenate(parts)
            assert np.isfinite(x[W.indices]).all()
            mapped.append(W @ x / volume)
        mapped = np.array(mapped)
        eq(mapped[0], 0)
        series[alias] = mapped[1:]
        with dataset(j2 / "response/comparison_maps.nc") as d:
            eq(d.cell.values, cells)
            report.setdefault("J2_map_max_K2", {})[alias] = abs(
                mapped[1:].var(0) - d[alias + "_local_variance_K2"].values
            ).max()
        diff(
            phase + " native Q",
            np.array(nodes),
            m[phase + "_native"].values,
            m.node.values,
            dates,
        )
        diff(
            phase + " fractional Q",
            np.array(nodes) @ m.model_map.values.T,
            m[phase].values,
            m.cell.values,
            dates,
        )
        diff(
            phase + " complete Q",
            mapped[:, ix],
            m[phase].values[:, full],
            cells[ix],
            dates,
        )
        if phase == "B0":
            diff(
                "B means Q",
                np.array(means) @ m.model_map.values.T,
                m.B_mean.values,
                m.cell.values,
                dates[:-1],
            )
            with dataset(b / "response/B0_common_grid.nc") as d:
                eq(d.time.values, dates[1:])
                eq(d.cell.values, cells)
                diff("B compact", mapped[1:], d.temperature_anomaly.values, cells)
        diff(phase + " 60 Q", mapped[1:, ix], m[phase].values[1:, full], cells[ix])
        with dataset(a / (long + "_common.nc")) as d:
            eq(d.cell.values, cells)
            all_dates = (np.datetime64("1979-02") + np.arange(480)).astype(
                "datetime64[ns]"
            )
            eq(d.endpoint_time.values, all_dates)
            if long == "L0":
                eq(d.forcing_month.values, all_dates[:-1])
            eq(all_dates[348:409], dates)
            history = read(a / (long + "_native_history.json"))
            eq(
                [x["forcing_month"] for x in history[1:]],
                list(map(str, all_dates[:-1].astype("datetime64[M]"))),
            )
            eq(
                [x["endpoint"] for x in history],
                list(map(str, all_dates.astype("datetime64[s]"))),
            )
            y = d.temperature_anomaly.values[348:409]
            series[long] = y[1:]
            diff(long + " complete Q", y[:, ix], m[long].values, cells[ix], dates)
            diff(field, y - mapped, delta[field].values, cells, dates)
    summaries(series, area, deep, m)
    for group in ("Global", "H_ge150"):
        values = [
            report["summaries"]["L/" + k + "/" + group][0][0]
            for k in ("Argo_A", "B0", "L0", "B_control")
        ]
        observed, old, new, control = values
        gap = read(a / "history_effect_relative_to_original_gaps.json")["L0/" + group]
        fraction = (new - old) / (observed - old)
        report.setdefault("effects", {})[group] = dict(
            gap_fraction=fraction,
            delta_from_record=fraction - gap["descriptive_signed_gap_change_fraction"],
            hypothetical_substitution_K2=control - old,
        )
    from records import replay

    with dataset(grid) as g, dataset(mask) as support:
        report["replay"] = replay(
            long_root / "execution_sources/offline_analysis" / src,
            series,
            g,
            support,
            check,
            read,
            w,
            dates[:-1].astype("datetime64[M]"),
        )


def summaries(series, area, deep, m):
    for name, v in series.items():
        records = read(w / (name + ".json"))["result"]["regions"]
        for group, use in [("Global", np.ones_like(deep)), ("H_ge150", deep)]:
            x = v[:, use]
            wt = area[use] / area[use].sum()

            def corr(z):
                left = z[:-1] - z[:-1].mean(0)
                right = z[1:] - z[1:].mean(0)
                return (left * right).sum(0) / np.sqrt(
                    (left**2).sum(0) * (right**2).sum(0)
                )

            z = x @ wt
            values = [x.var(0) @ wt, corr(x) @ wt, z.var(), corr(z)]

            def compare(rec, key):
                ref = [
                    rec["area_mean_local_variance_K2"],
                    rec["area_mean_local_acf"][0],
                    rec["regional_mean_temporal_variance_K2"],
                    rec["regional_acf"][0],
                ]
                report["summaries"][key + "/" + name + "/" + group] = [
                    values,
                    (np.array(values) - ref).tolist(),
                ]

            compare(records[group], "L")
            if name in ("B0", "B_control"):
                compare(read(j2 / "response/statistics.json")[name][group], "J2")
            if name in ("B0", "Argo_A"):
                compare(read(b / "response/statistics.json")[name][group], "B")
    whole = read(q / "states.json")["fractional_reference_whole"]
    mask = m.complete.values.astype(bool)
    weights = m.area.values[mask]
    for key in ("B0", "control", "L0", "L_control"):
        x = m[key].values[1:]
        if x.shape[1] == len(mask):
            x = x[:, mask]
        x = x - x.reshape(5, 12, -1).mean(0)[np.arange(60) % 12]
        value = np.average(x.var(0), weights=weights)
        report["summaries"]["Q/whole/" + key] = [
            value,
            value - whole["local"]["states"][key]["variance"],
        ]
    states = read(q / "states.json")["fractional_reference"]
    for key in ["B_mean", "B0", "control", "Argo", "E_mean"]:
        x = m[key].values
        if x.ndim == 3:
            x = x[0]
        x = x[-60:]
        x = x - x.reshape(5, 12, -1).mean(0)[np.arange(60) % 12]
        wt = m.area.values / m.area.values.sum()
        for scale, value in [("local", x.var(0) @ wt), ("regional", (x @ wt).var())]:
            report["summaries"]["Q/" + key + "/" + scale] = [
                value,
                value - states[scale]["states"][key]["variance"],
            ]


try:
    run()
    report["finished"] = True
finally:
    report.update(
        seconds=time.monotonic() - start,
        mac_peak_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    (out / "audit.json").write_text(
        json.dumps(report, default=str, allow_nan=False, indent=1)
    )
