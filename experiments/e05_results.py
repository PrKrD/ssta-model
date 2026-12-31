"""Consolidate compact tables and report figures from sealed measurements."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from e05_work import D, atomic, mark, read, sha

from ssta_model.archive import PROFILES


def get(name):
    path = D / (name + ".json")
    r = read(path)
    if (D / "progress.json").exists():
        assert any(
            e.get("sha") == sha(path) for e in read(D / "progress.json")["events"]
        )
    return r["result"]


def pareto(rows, axes):
    def scores(r):
        return np.array(
            [
                r["size"],
                r["encode"] + r["write"],
                r["read"]["all"],
                r["read"]["map"],
                r["rms"],
                r["maximum"],
            ]
        )[axes]

    return {
        k: [
            j
            for j, v in rows.items()
            if (scores(v) <= scores(r)).all() and (scores(v) < scores(r)).any()
        ]
        for k, r in rows.items()
    }


def build():
    inv = get("inventory")
    inv["rows"] = {k: v for k, v in inv["rows"].items() if v[1] >= 50000000}
    screen = {p.stem[7:]: get(p.stem) for p in sorted(D.glob("screen-*.json"))}
    assert len(screen) == 23
    replay = get("replay")
    policy = {}
    for k, (dtype, q) in PROFILES.items():
        samples = replay[k]
        s = samples[0]["size"]
        setup = sum(v for name, v in s["files"].items() if "/" not in name)
        policy[k] = dict(
            dtype=dtype,
            scale_K=q or None,
            offset_K=0,
            half_step_K=q / 2,
            compression="NetCDF4 shuffle deflate 1 map chunks",
            first_bytes=s["logical"],
            setup_bytes=setup,
            annual_bytes=s["logical"] - setup,
            median_seconds={
                name: float(np.median([r[name] for r in samples]))
                for name in ("setup", "write", "verify", "load")
            },
        )
    live = {k: get("live-" + k) for k in ("bare", "routine", "reference", "restart")}
    live["bare"].pop("budgets")
    stats = {}
    for h in ("north", "south"):
        stats[h] = get("stats-" + h)
        r = stats[h]["routine"]
        for rows in (r, r["holdout"]):
            for k, v in rows["B0"]["regions"].items():
                w = rows["control"]["regions"][k]
                for a in (v, w):
                    assert (
                        max(map(abs, a["change"][:2])) < 0.00005
                        and abs(a["change"][2]) < 0.0005
                    )
                gap = v["original"][1] - w["original"][1]
                assert gap * (gap + v["change"][1] - w["change"][1]) > 0
            for key in ("control", "B0"):
                assert rows[key]["maximum"] < 0.000051
        for row in stats[h].values():
            for scope in (row, row["holdout"]):
                for key in ("control", "B0", "own"):
                    if key in scope:
                        for v in scope[key]["regions"].values():
                            for label in ("original", "change"):
                                v[label] = [float("%.7g" % x) for x in v[label]]
    out = dict(
        base="55a13277c9acbd90c67e53fabea1510e0f37da02",
        inventory=inv,
        screen=screen,
        dominated_by={
            "all": pareto(screen, [0, 1, 2, 3, 4, 5]),
            "bytes_write_full_rms": pareto(screen, [0, 1, 2, 4]),
            "bytes_rms": pareto(screen, [0, 4]),
        },
        policy=policy,
        live=live,
        preview_chain=get("chain"),
        products=get("products"),
        replay=replay,
        statistics=stats,
        cadence={h: get("dense-" + h) for h in stats},
        identities={
            p.name: sha(p)
            for p in sorted(D.glob("*.json"))
            if p.stem.startswith(
                ("stats-", "dense-", "north-", "south-", "live-", "screen-")
            )
            or p.stem in ("products", "sources", "replay", "inventory")
        },
        drivers={p.name: sha(p) for p in sorted(Path("experiments").glob("e05*.py"))},
    )
    atomic(D / "results.json", out)
    return out


def figures(out):
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "axes.grid": True,
            "grid.alpha": 0.2,
        }
    )
    navy, teal, red = "#223d63", "#008377", "#c14c30"
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    a, b, c, d = axes.flat
    keys = ["E04 evidence", "other runs", "data/raw", "data/processed", "A studies"]
    a.barh(
        keys[::-1],
        [out["inventory"]["rows"]["group:" + k][1] / 1e9 for k in keys[::-1]],
        color=navy,
    )
    a.set(title="Local storage · largest groups", xlabel="GB, unique inodes")
    for k, r in out["screen"].items():
        x = r["size"] / 1e6
        color = navy if not r["rms"] else teal if k.startswith("q") else red
        if r["rms"]:
            b.scatter(x, r["rms"] * 1000, c=color)
            b.scatter(x, r["maximum"] * 1000, marker="_", c=color)
        c.scatter(x, (r["write"] + r["encode"]) * 1000, color=color)
        c.scatter(x, r["read"]["all"] * 1000, marker="x", color=color)
        if k in ("q0.1", "q10", "f4", "f2", "q50"):
            b.annotate(
                k,
                (x, r["rms"] * 1000),
                xytext=(7, 9) if k == "f2" else (5, -11) if k == "q0.1" else (5, -5),
                textcoords="offset points",
            )
        if k in ("tile", "level9", "raw", "shuffle", "q0.1"):
            c.annotate(
                k,
                (x, (r["write"] + r["encode"]) * 1000),
                xytext=(-29, -1) if k == "level9" else (4, 6),
                textcoords="offset points",
            )
    b.set(
        yscale="log",
        xlabel="Annual payload (MB)",
        ylabel="mK",
        title="Lossy fields · RMS (dot), maximum (dash)",
    )
    c.set(
        yscale="log",
        xlabel="Annual payload (MB)",
        ylabel="ms",
        title="Encode + write (dot), decode (×)",
    )
    years = np.array([1, 10, 50, 100, 1000])
    for (k, v), color in zip(out["policy"].items(), (navy, teal, red)):
        d.loglog(
            years,
            (v["setup_bytes"] + years * v["annual_bytes"]) / 1e6,
            "o-",
            label=k,
            color=color,
        )
    d.legend()
    d.set(title="Projected paired collections", xlabel="Years per member", ylabel="MB")
    fig.savefig(D / "frontier.png", dpi=155)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.6), layout="constrained")
    a, b, c, d = axes.flat
    p = D.parent / "e04g6a/lS/L0/north/2009-01.npy"
    assert sha(p) == read(D / "sources.json")[str(p)][0]
    x = np.load(p)
    im = a.imshow(
        (np.rint(x / 0.0001) * 0.0001 - x) * 1e6,
        cmap="RdBu_r",
        aspect="auto",
        vmin=-50,
        vmax=50,
    )
    a.set(
        title="North · January 2009 endpoint error (µK)",
        xlabel="Longitude index",
        ylabel="Latitude index",
    )
    fig.colorbar(im, ax=a, shrink=0.72)
    for i, (k, color) in enumerate(
        zip(("single", "routine", "visual"), (navy, teal, red))
    ):
        v = out["statistics"]["north"][k]
        b.bar(
            np.arange(3) + 0.24 * (i - 1),
            [
                v["paired"]["parents"]["relative"],
                v["numerical"]["direct"]["relative"],
                v["numerical"]["parents"]["relative"],
            ],
            width=0.23,
            color=color,
            label=k,
        )
        rows = v["B0"]["regions"]
        c.scatter(
            range(len(rows)),
            [abs(r["change"][2]) for r in rows.values()],
            label=k,
            color=color,
        )
    b.set(
        yscale="log",
        title="North · relative RMS discrepancy",
        xticks=range(3),
        xticklabels=["B0 − control", "D − R direct", "D − R parents"],
    )
    b.legend()
    c.set(
        yscale="log",
        title="North · absolute lag-one correlation change",
        xticks=range(len(rows)),
    )
    c.set_xticklabels(rows, rotation=35, ha="right")
    for i, (h, color) in enumerate(zip(("north", "south"), (navy, teal))):
        keys = ["half", "daily", "dailyMean", "mean", "endpoint"]
        d.bar(
            np.arange(5) + 0.34 * (i - 0.5),
            [out["cadence"][h][k]["reconstruction"] * 1000 for k in keys],
            width=0.34,
            label=h,
            color=color,
        )
    d.set(
        title="February reconstruction RMS (mK)",
        xticks=range(5),
        xticklabels=["12 h", "daily", "day mean", "month mean", "endpoint"],
    )
    d.legend()
    fig.savefig(D / "effects.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    mark("report", "running")
    out = build()
    figures(out)
    print(out["policy"], out["dominated_by"])
