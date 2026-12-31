"""Read-only comparisons of E06 campaigns; write compact results and figure."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from e06 import CASES, D, read, write

from ssta_model.archive import Collection
from ssta_model.execution import input_files
from ssta_model.file_identity import digest

PHASE = {"B0": "L0", "control": "L_control"}


def pinned(p, manifest):
    assert [digest(p), p.stat().st_size] == manifest[str(p)], p
    return p


def exact(x, y):
    np.testing.assert_array_equal(x, y)
    assert (
        np.isfinite(x).any()
        and x[np.isfinite(x)].tobytes() == y[np.isfinite(y)].tobytes()
    )


def load_case(name):
    result = read(D / (name + ".json"))
    assert result["key"] == digest(D / "freeze.json") and result["case"] == list(
        CASES[name]
    )
    for p, pin in result.pop("files").items():
        assert digest(p) == pin, p
    history = [read(p) for p in sorted((D / name).glob("stage-*.json"))]
    rows = {m: r for block in history for m, r in block["rows"].items()}
    assert len(rows) == result["months"] and all(
        b["key"] == result["key"] for b in history
    )
    result["checkpoints_s"] = sum(b["checkpoint_s"] for b in history)
    result["total_s"] = sum(
        result[k] for k in ("init", "setup", "seconds", "verify", "checkpoints_s")
    )
    result["years_per_hour"] = 300 * len(rows) / result["total_s"]
    result["batch_s"] = [b["seconds"] for b in history]
    entries = [r for group in rows.values() for r in group.values()]
    for k in (
        "solves",
        "steps",
        "integration_seconds",
        "audit_seconds",
        "output_seconds",
        "advection_substeps",
        "coupling_intervals",
        "linear_s",
        "advection_s",
    ):
        if k in entries[0] or k in entries[0].get("budget", {}):
            result[k] = sum(r.get(k, r.get("budget", {}).get(k, 0)) for r in entries)
    return result, rows


def fields(name, result, h):
    c = Collection(D / name / "fields", result["tip"])
    c.verify(require_complete=True)
    for i in range(len(c.blocks)):
        with c.open(h, batch=i) as ds:
            for j, t in enumerate(ds.time.values):
                yield t, {k: ds[k].isel(time=j).values for k in ds.data_vars}


def physical(h, rows, result, report):
    pins = read("runs/e04g6a/completion.json")["products"]
    with xr.open_dataset(D / "five" / "fields" / f"geometry-{h}.nc") as g:
        wet = g.active.values.astype(bool)
        area = g.area.values[wet]
        capacity = 1025 * 3990 * area * g.H.values[wet]
        lat, lon = np.meshgrid(g.latitude, g.longitude, indexing="ij")
    _, _, pc, coefs = input_files()[h].values()
    with xr.open_dataset(pc) as s, xr.open_dataset(coefs) as a:
        scores = s.standardized_pc.load()
        maps = [a[k].values[:, wet] for k in ("turbulent", "ekman")]
    old = {k: np.zeros_like(area) for k in PHASE}
    series = []
    for (m, group), (t, obs) in zip(
        rows.items(), fields("five", result, h), strict=True
    ):
        assert t == np.datetime64(m) + 1
        dt = float((t - np.datetime64(m + "-01")) / np.timedelta64(1, "s"))
        pc = scores.sel(time=m + "-01").values
        flux = [np.sum(pc[:, None] * a, axis=0) * area * dt for a in maps]
        refs = {}
        for k, label in PHASE.items():
            root = Path("runs/e04g6a/lS") / label / h / m
            refs[k] = np.load(pinned(root.with_suffix(".npy"), pins))
            exact(obs[k], refs[k])
            assert (
                np.array_equal(np.isfinite(obs[k]), wet)
                and np.isnan(obs[k][~wet]).all()
            )
            r = group[k + "/" + h]
            b = r["budget"]
            assert b == read(pinned(root.with_suffix(".json"), pins))["budget"]
            x = obs[k][wet]
            heat = capacity * (x - old[k])
            old[k] = x
            for key, work in zip(
                (
                    "atmospheric_forcing_J",
                    "ekman_mean_gradient_J",
                    "heat_content_change_J",
                ),
                [*flux, heat],
                strict=True,
            ):
                err = abs(work.sum() - b[key]) / max(1, np.abs(work).sum())
                report[key + "_scaled"] = max(report.get(key + "_scaled", 0), err)
                assert err < 1e-10, (m, key, err, b[key], work.sum())
            for key, limit in dict(
                solver_relative_residual=1e-10,
                maximum_budget_residual_w_m2=1e-6,
                whole_step_relative_budget=1e-8,
                advection_relative_budget_residual=1e-10,
                advection_max_absolute_face_CFL=0.5,
                stage_relative=1e-10,
                import_relative=1e-12,
            ).items():
                val = abs(r.get(key, b.get(key)) or 0)
                assert val <= limit
                report[key] = max(report.get(key, 0), val)
            assert b["coupling_pieces"] * 43200 == dt
        exact(obs["B0"] - obs["control"], refs["B0"] - refs["control"])
        if h == "north":
            box = wet & (lat >= 30) & (lat <= 45) & (lon >= 280) & (lon <= 315)
            series.append(
                [np.average(obs[k][box], weights=g.area.values[box]) for k in PHASE]
            )
    return np.array(series), obs["B0"], lon, lat


def short(cases, rows):
    pins = read("runs/e04g5d/completion.json")["products"]
    bounds = {"visual": 0.0, "routine": 0.0}
    for h in ("north", "south"):
        for k, label in PHASE.items():
            p = Path("runs/e04g5d/aR/output") / label / h / "2008-02/states.nc"
            with xr.open_dataset(pinned(p, pins)) as ds:
                exact(
                    np.load(D / "R" / f"2008-02-{k}-{h}.npy"),
                    ds.temperature_anomaly.values[-1],
                )
        for name in ("reference", "resume", "visual", "routine"):
            daily = name == "routine"
            dates = np.arange(
                np.datetime64("1999-12-01", "D" if daily else "M") + 1,
                np.datetime64("2000-03-01", "D" if daily else "M") + 1,
            )
            for date, (stamp, obs) in zip(
                dates, fields(name, cases[name], h), strict=True
            ):
                assert date == stamp
                if (
                    stamp.astype("datetime64[D]")
                    .astype("datetime64[M]")
                    .astype("datetime64[D]")
                    != stamp
                ):
                    continue
                m = str(stamp.astype("datetime64[M]") - 1)
                for k, x in obs.items():
                    file = f"{m}-{k}-{h}.npy"
                    y = np.load(D / "D" / file)
                    if name in bounds:
                        np.testing.assert_array_equal(np.isnan(x), np.isnan(y))
                        bounds[name] = max(bounds[name], float(np.nanmax(abs(x - y))))
                    else:
                        exact(x, y)
                        assert (
                            rows[name][m][k + "/" + h]["budget"]
                            == rows["D"][m][k + "/" + h]["budget"]
                        )
                    if name == "reference":
                        for variant in ("C", "verify", "interactive"):
                            exact(np.load(D / variant / file), y)
    assert bounds["visual"] <= 0.005 and bounds["routine"] <= 0.00005
    return bounds


def main():
    if not __debug__:
        raise RuntimeError("Qualification requires assertions")
    cases, rows = {}, {}
    for name in CASES:
        cases[name], rows[name] = load_case(name)
    audits = {}
    for name in ("R", "verify"):
        records = [read(p) for p in (D / name).glob("*/run/*/*/*/audit.json")]
        assert len(records) == 4 * len(rows[name])
        assert all(r["passed"] == (name == "R") for r in records)
        audits[name] = {
            k: max(x[k] for x in records)
            for k in (
                "boundary_import_relative_error",
                "cellwise_closure_K",
                "heat_content_change_relative_error",
            )
        }
        audits[name].update(
            {
                k: max(x["physical_guard_summary"][k] for x in records)
                for k in records[0]["physical_guard_summary"]
            }
        )
    for name in ("first", "last", "D", "C", "routine", "reference", "resume"):
        for m, group in rows[name].items():
            for k, entry in group.items():
                if name in ("first", "last"):
                    field = np.load(D / name / (m + "-" + k.replace("/", "-") + ".npy"))
                    assert np.isfinite(field).any() and not np.isinf(field).any()
                else:
                    assert entry["budget"] == rows["D"][m][k]["budget"]
    maxima = {}
    series, x, lon, lat = physical("north", rows["five"], cases["five"], maxima)
    physical("south", rows["five"], cases["five"], maxima)
    bounds = short(cases, rows)
    sd = np.std(np.column_stack([series, series[:, 0] - series[:, 1]]), axis=0)
    write(
        D / "results.json",
        dict(
            freeze=read(D / "freeze.json"),
            cases=cases,
            peaks=maxima,
            audits=audits,
            counts=dict(
                exact_endpoints=240,
                exact_contrasts=120,
                exact_budgets=240,
                matched_R=4,
                short_per_arm=12,
                daily_per_stream=91,
            ),
            units=dict(
                archive="bytes",
                rss="bytes on Darwin",
                init="s",
                setup="s",
                verify="s",
                seconds="s incl. output",
                batch_s="s",
            ),
            packing_max_K=bounds,
            regional_sd_K=sd.tolist(),
            final_north_B0_J=rows["five"]["2013-01"]["B0/north"]["budget"][
                "heat_content_change_J"
            ],
        ),
    )
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.6), layout="constrained")
    a, b, c, d = axes.ravel()
    mesh = a.pcolormesh(lon, lat, x, cmap="RdBu_r", vmin=-2, vmax=2, rasterized=True)
    a.set_facecolor("#ddd")
    a.set(
        title="January 2013 endpoint · B0", xlabel="Longitude °E", ylabel="Latitude °N"
    )
    fig.colorbar(mesh, ax=a, label="K", extend="both")
    for data, label in zip(
        [*series.T, series[:, 0] - series[:, 1]],
        ["B0", "Control", "Difference"],
        strict=True,
    ):
        b.plot(np.arange(1, 61), data, label=label, lw=1.4)
    b.legend(ncol=3, fontsize=8)
    b.set(
        title="30–45°N, 280–315°E · area means",
        xlabel="Month from February 2008 (1)",
        ylabel="K",
    )
    labels = ["Thermal", "Stage", "Advection", "Monthly", "Import"]
    values = [
        maxima[k]
        for k in (
            "solver_relative_residual",
            "stage_relative",
            "advection_relative_budget_residual",
            "whole_step_relative_budget",
            "import_relative",
        )
    ]
    c.barh(
        labels, np.array(values) / [1e-10, 1e-10, 1e-10, 1e-8, 1e-12], color="#137674"
    )
    c.set(
        xscale="log",
        xlim=(1e-9, 1),
        title="Five years · peak relative residual / limit",
        xlabel="Fraction of limit (1 = gate)",
    )
    names = ["D", "C", "interactive", "reference", "routine", "verify"]
    d.barh(names, [cases[k]["total_s"] for k in names], color="#325577")
    d.set(
        title="Dec 1999 – Feb 2000 · paired run",
        xlabel="Seconds including startup and checks",
    )
    fig.savefig(D / "qualification.png", dpi=155)


if __name__ == "__main__":
    main()
