"""A04c: audited postprocessing. Run with a fresh atlas name."""

import argparse
import csv

import matplotlib.pyplot as plt
import numpy as np
from a04c import BASE, a03, audit, case, inputs, p, rm, rr, table
from matplotlib.patches import Rectangle

SCI = BASE / "science"
REC = BASE / "recover"
COL = ["#173a60", "#bc4629", "#008572"]
METHOD = ["parent", "linear", "shear"]
DAY = np.arange(57) / 2


def read(folder, file):
    with (folder / (file + ".csv")).open() as f:
        return list(csv.DictReader(f))


def series(folder, key, file="metrics"):
    rows = read(folder, file)
    if file == "metrics":
        rows = rows[12:69]
    return np.array([float(row[key]) for row in rows])


def arm(k, h=600, t=1):
    return SCI / f"{h}_{k}_{t}"


def save(fig, out, name):
    fig.savefig(out / (name + ".pdf"))
    fig.savefig(out / (name + ".png"), dpi=180)
    fig.savefig(out / (name + "_proof.png"), dpi=48)
    plt.close(fig)


def panel(title, n=2):
    fig, axes = plt.subplots(1, n, figsize=(5.1 * n, 4.2), layout="constrained")
    fig.suptitle(title, fontsize=14, weight="bold", color=COL[0])
    return fig, axes


def raster(ax, lon, lat, val, step, **kwargs):
    x, y = np.asarray(lon), np.asarray(lat)
    grid = np.full((round(np.ptp(y) / step) + 1, round(np.ptp(x) / step) + 1), np.nan)
    grid[
        np.rint((y - y.min()) / step).astype(int),
        np.rint((x - x.min()) / step).astype(int),
    ] = val
    return ax.imshow(
        grid,
        origin="lower",
        interpolation="nearest",
        aspect="auto",
        extent=(
            x.min() - step / 2,
            x.max() + step / 2,
            y.min() - step / 2,
            y.max() + step / 2,
        ),
        **kwargs,
    )


def field(ax, lon, lat, val, title, unit, limit=None, step=0.5):
    im = raster(
        ax,
        lon,
        lat,
        val,
        step,
        cmap="RdBu_r" if limit else "viridis",
        vmin=-limit if limit else None,
        vmax=limit,
    )
    ax.set(title=title, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
    ax.figure.colorbar(im, ax=ax, label=unit, shrink=0.82)


def maps(out, c, n, m):
    dist = rm.distance(c.lat, c.lon).ravel()

    def coords(ids):
        return c.lon[ids % 720] - 360, c.lat[ids // 720]

    fig, axes = panel("February 2009   /   wet support and control volumes")
    j = np.flatnonzero(c.active & (dist <= 900))
    from matplotlib.colors import ListedColormap

    colors = ["#b7d3de", "#36668a"]
    raster(
        axes[0],
        *coords(j),
        (dist[j] <= 600).astype(float),
        0.5,
        cmap=ListedColormap(colors),
    )
    for h, color in zip([900, 600], colors, strict=True):
        axes[0].scatter([], [], color=color, marker="s", label=f"{h} km")
    axes[0].add_patch(Rectangle((-45, 48), 15, 8, fill=False, color=COL[1], lw=2))
    axes[0].set(
        title="Active parent centres • Q3 box",
        xlabel="Longitude (°E)",
        ylabel="Latitude (°N)",
    )
    axes[0].legend()
    for val, label, color in [(False, "Clipped", COL[1]), (True, "Complete", COL[0])]:
        q = m.complete.values.astype(bool) == val
        axes[1].scatter(
            m.longitude.values[q],
            m.latitude.values[q],
            s=95,
            marker="s",
            label=label,
            color=color,
        )
    axes[1].set(
        title="Q120 • 90 complete + 30 clipped",
        xlabel="Longitude (°E)",
        ylabel="Latitude (°N)",
        ylim=(47, 56),
    )
    axes[1].legend(ncols=2, loc="lower center", fontsize=8)
    save(fig, out, "support")
    fig, axes = panel("Child reconstruction   /   900 km halo")
    z = np.load(SCI / "900_shear.npz")
    ids = z["ci"]
    full = z["wet"].all(1)
    j = np.flatnonzero(c.active & (dist <= 900))
    a = rm.children(j)
    wet = n.active[a]
    field(
        axes[0],
        *coords(j),
        wet.sum(1),
        "Inherited thermal support",
        "children per parent",
    )
    field(
        axes[1],
        *coords(ids[full]),
        z["cycle"][full] / 1e3,
        "Shear circulation • clockwise positive",
        "10³ m³/s",
        abs(z["cycle"]).max() / 1e3,
    )
    save(fig, out, "connectivity")
    fig, axes = panel("Legacy recovery   /   deviation from archived B0", 3)
    extra = []
    for ax, h in zip(axes[:2], [600, 900], strict=True):
        folder = REC / f"{h}_legacy_1"
        with np.load(folder / "sample.npz") as f:
            ids = f["ids"]
            err = f["final"] - c.hist[-1, ids]
            field(ax, *coords(ids), err * 1e3, f"Day 28 • {h} km", "mK", 0.16)
            for lo, hi in [(0, h - 100), (h - 100, h)]:
                sel = (dist[ids] > lo - 1e-6) & (dist[ids] <= hi)
                extra.append(
                    dict(
                        halo=h,
                        min_km=lo,
                        max_km=hi,
                        rms=np.sqrt(
                            np.average(err[sel] ** 2, weights=c.volume[ids[sel]])
                        ),
                        maximum=max(abs(err[sel])),
                    )
                )
        axes[2].semilogy(DAY[1:], abs(series(folder, "delta")[1:]), label=f"{h} km")
    axes[2].set(title="Q90 absolute contrast error", xlabel="Day", ylabel="K²")
    axes[2].legend()
    table(out / "recovery.csv", extra)
    save(fig, out, "recovery")
    fig, axes = panel("Day 28   /   common Q120 footprints • 600 km", 3)
    vals = [
        m.model_map.values @ np.load(arm(k) / "sample.npz")["q"][-1] for k in METHOD
    ]
    bound = max(abs(np.array(vals)).ravel())
    for ax, val, title in zip(
        axes,
        vals[:2] + [vals[1] - vals[0]],
        ["Parent", "Linear • restricted", "Linear minus parent"],
        strict=True,
    ):
        delta = ax is axes[2]
        field(
            ax,
            m.longitude,
            m.latitude,
            val * (1000 if delta else 1),
            title,
            "mK" if delta else "K",
            max(abs(val)) * 1000 if delta else bound,
            1,
        )
    save(fig, out, "temperature")


def response(out):
    fig, axes = panel("Q90   /   matched half-day samples • 600 km", 3)
    for k, color in zip(METHOD, COL, strict=True):
        axes[0].plot(DAY, 1e3 * series(arm(k), "C"), color=color, label=k, lw=2)
        if k != "parent":
            axes[1].plot(DAY, 1e6 * series(arm(k), "delta"), color=color)
            axes[2].plot(DAY, 100 * series(arm(k), "G"), color=color)
    for a, label, unit in zip(
        axes,
        ["Spatial contrast", "Fine minus parent", "Gain relative to fine"],
        ["10⁻³ K²", "10⁻⁶ K²", "%"],
        strict=True,
    ):
        a.set(title=label, xlabel="Day", ylabel=unit)
        if a is not axes[0]:
            a.axhline(0, color=".6", lw=1)
    axes[0].legend()
    save(fig, out, "evolution")
    fig, axes = panel("Partition sensitivity   /   time-mean instantaneous contrast")
    for ax, k in zip(axes, METHOD[1:], strict=True):
        rows = read(arm(k), "metrics")[::69]
        for i, key in enumerate(["C12", "C24", "C"]):
            ax.bar(
                np.arange(4) + (i - 1) * 0.24,
                [1e6 * (float(row[key]) - float(row["ref_" + key])) for row in rows],
                0.23,
                label=["1°–2°", "2°–4°", "1°–4°"][i],
                color=COL[i],
            )
        ax.axhline(0, color=".5", lw=0.8)
        ax.set(
            title=k.capitalize() + " minus parent",
            ylabel="10⁻⁶ K²",
            xticks=range(4),
            xticklabels=["Q90", "Q90 shift", "Q120", "Q120 shift"],
        )
        ax.legend(fontsize=8)
    save(fig, out, "scales")
    fig, axes = panel("Native temperature half-square   /   600 km • not Q90 variance")
    keys = [
        "mc",
        "diffusion",
        "up",
        "damping",
        "atmosphere",
        "ekman",
        "open",
        "cut",
        "diffusive_cut",
    ]
    for i, k in enumerate(METHOD):
        ax = axes[0]
        sums = [series(arm(k), "E_" + j, "budget").sum() / 1e12 for j in keys]
        ax.barh(
            np.arange(len(keys)) + (i - 1) * 0.26, sums, 0.25, color=COL[i], label=k
        )
        axes[1].plot(
            DAY[1:],
            series(arm(k), "E_mc", "budget").cumsum() / 1e12,
            color=COL[i],
            label=k,
        )
    ax.set(
        yticks=range(len(keys)),
        yticklabels=[
            "MC",
            "Diffusion",
            "Upward",
            "Damping",
            "Atmosphere",
            "Ekman",
            "Real open",
            "Cut advection",
            "Cut diffusion",
        ],
        title="Selected signed monthly terms",
        xlabel="10¹² K² m³",
    )
    axes[1].set(title="Cumulative MC work", xlabel="Day", ylabel="10¹² K² m³")
    axes[1].legend()
    save(fig, out, "work")


def summary(out, c, m):
    allrows = []
    power = []
    checks = []
    for h in (600, 900):
        for k in METHOD:
            for t in (1, 2):
                folder = arm(k, h, t)
                metrics = read(folder, "metrics")
                q = np.load(folder / "sample.npz")["q"]
                rm.verify(q[0], c.hist[0, m.node.values])
                par = np.load(arm("parent", h, t) / "sample.npz")["q"]
                for count in (90, 120):
                    use = (
                        (m.model_map.values[m.complete.values.astype(bool)] > 0).any(0)
                        if count == 90
                        else np.ones(q.shape[1], bool)
                    )
                    for label, wt in [("area", c.area), ("volume", c.volume)]:
                        w = wt[m.node.values] * use
                        checks.append(
                            dict(
                                arm=folder.name,
                                q=count,
                                weight=label,
                                rms=np.sqrt(rr.average((q - par) ** 2 @ (w / w.sum()))),
                            )
                        )
                allrows.extend(
                    dict(arm=folder.name, **x)
                    for x in metrics
                    if x["window"] == "month"
                )
                for win, (i, j) in rr.WINDOWS.items():
                    data = read(folder, "budget")[i * t : j * t]
                    power.append(
                        dict(
                            arm=folder.name,
                            window=win,
                            **{
                                key: sum(float(row[key]) for row in data)
                                for key in data[0]
                                if key.startswith(("E_", "T_", "stage"))
                                and not key.endswith("scaled")
                            },
                        )
                    )
    table(out / "monthly.csv", allrows)
    table(out / "work.csv", power)
    table(out / "paired.csv", checks)
    fig, axes = panel("Predeclared decision   /   Q90 • primary origin")
    for i, k in enumerate(METHOD[1:]):
        for j, h in enumerate([600, 900]):
            gains = [float(read(arm(k, h, t), "metrics")[0]["G"]) * 100 for t in (1, 2)]
            axes[0].plot(
                [1, 2],
                gains,
                color=COL[i + 1],
                ls="--" if j else "-",
                marker="o" if j else "s",
                mfc="white" if j else COL[i + 1],
                label=f"{k} {h} km",
            )
    axes[0].set(
        title="Halos overlap at plot precision",
        xticks=[1, 2],
        xticklabels=["12 h", "6 h"],
        xlabel="ABA interval",
        ylabel="Gain (%)",
        xlim=(0.9, 2.1),
        ylim=(-0.185, 0.01),
    )
    axes[0].legend(ncols=2, fontsize=8, loc="lower center")
    result = p.read(SCI / "decision.json")
    ax = axes[1]
    ax.axis("off")
    ax.set_title(result["outcome"] + " • primary decision")
    labels = [
        "Recovery RMS",
        "Recovery contrast",
        "Temporal",
        "Halo",
        "Reconstruction",
        "Flux difference",
        "Gain range",
    ]
    recovery = p.read(REC / "receipt.json")["runs"]
    values = [
        f"{100 * max(v['recovery']['Q90_volume']['relative'] for v in recovery.values()):.2e}%",
        f"{100 * max(abs(float(read(REC / key, 'metrics')[0]['relative'])) for key in recovery):.2e}%",
        f"{result['temporal'] * 100:.4f}%",
        f"{result['halo'] * 100:.2e} pp",
        f"{result['reconstruction'] * 100:.4f} pp",
        f"{result['distinct'] * 100:.2f}%",
        f"{100 * result['minimum']:.3f} to {100 * result['maximum']:.3f}%",
    ]
    limits = ["<1%", "<1%", "<1%", "<1 pp", "<2 pp", "≥0.1%", ">10%"]
    tab = ax.table(
        cellText=list(zip(labels, values, limits, strict=True)),
        colLabels=["Check", "Measured", "Gate"],
        cellLoc="center",
        bbox=[0, 0.05, 1, 0.9],
        colWidths=[0.39, 0.42, 0.19],
    )
    tab.auto_set_font_size(False)
    tab.set_fontsize(9)
    for (i, j), cell in tab.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor("#f6ded4" if i == 7 else "#def0ee" if i else "#d7e4f0")
    save(fig, out, "decision")


def verify_mesh(out, c, n):
    rows = []
    for h in (600, 900):
        for k in METHOD:
            z = rm.mesh(c, n, h, k)
            e = z.e
            valid = c.core[z.par]
            target = c.div[z.par[valid]] * z.v[valid] / c.volume[z.par[valid]]
            actual = z.div[valid]
            assert not np.any(actual * target < 0)
            stat = dict(
                halo=h,
                method=k,
                max_div_error=max(abs(actual - target)),
                max_speed=max(e.speed),
            )
            if k != "parent":
                with np.load(SCI / f"{h}_{k}.npz") as f:
                    for key, v in z.info.items():
                        np.testing.assert_array_equal(f[key], v)
                full = z.info["wet"].all(1)
                internal = z.info["internal"]
                cycle = z.info["cycle"][full]
                assert np.all(z.info["rank"][full] == 3)
                assert np.all(z.info["rank"][~full] == z.info["wet"][~full].sum(1) - 1)
                if k == "linear":
                    base = internal
                else:
                    rm.verify(
                        (internal - base) @ rm.INC.T, 0, abs(base).sum(1)[:, None]
                    )
                    rm.verify(internal[~full], base[~full])
                stat.update(
                    full=full.sum(),
                    unique=(~full).sum(),
                    internal_rms=np.sqrt(np.mean(internal**2)),
                    cycle_rms=np.sqrt(np.mean(cycle**2)),
                    nonzero_cycles=(abs(cycle) > 1e-8).sum(),
                    max_internal_speed=max(
                        e.speed[n.mapping[e.left] == n.mapping[e.r]]
                    ),
                )
            rows.append(stat)
    table(out / "geometry.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    name = parser.parse_args().name
    assert name.isidentifier() and __debug__
    data = inputs()
    a03.verify(data)
    for folder in [REC, SCI]:
        audit(folder)
    c, n, m = case.load(data)
    out = BASE / name
    out.mkdir()
    verify_mesh(out, c, n)
    maps(out, c, n, m)
    response(out)
    summary(out, c, m)
