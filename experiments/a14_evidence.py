"""Extract already published summaries; no new model or observation analysis."""

import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
from a14 import D, checksum, read, save

K = Path("runs/scientific_analysis/v04k_model_adequacy")
L = Path(
    "runs/scientific_analysis/v04l_long_historical_reference/analysis/windows/O02_Feb2008_60"
)
Q = Path("runs/a03/primary/Q120.json")
B = Path("runs/a12/bands.csv")
S = Path("runs/a07/layer.csv")
V = "area_mean_local_variance_K2"


def ratio(a, b):
    assert a >= 0 and b > 0
    return dict(model=a, reference=b, variance_ratio=a / b, sd_ratio=math.sqrt(a / b))


def extract():
    inputs = read(D / "declaration.json")["inputs"]
    sealed = read(K / "integrity.json")
    refs = {}
    for p in (
        K / "comparison_table.json",
        K / "experiment_matrix.json",
        Q,
        B,
        S,
        *[L / (x + ".json") for x in ["Argo_A", "B0", "L0", "L_control", "B_control"]],
    ):
        sha = checksum(p)
        assert sha == (sealed if p.parent == K else inputs)[str(p)]
        refs[str(p)] = sha
    k = read(K / "comparison_table.json")
    a = k["Argo_A"][V]
    m = {
        x: dict(
            **ratio(y[V], a),
            local_lag1=y["area_mean_local_acf"][0],
            regional=y["regional_mean_temporal_variance_K2"],
            mean_local_sd=y["area_mean_local_std_K"],
        )
        for x, y in k.items()
    }
    for x in ["Argo_A", "B0", "L0", "B_control", "L_control"]:
        reg = read(L / (x + ".json"))["result"]["regions"]
        for name, y in reg.items():
            reg[name] = {
                V: y[V],
                "acf1": y["area_mean_local_acf"][0],
                "regional": y["regional_mean_temporal_variance_K2"],
            }
        if x in m:
            assert abs(m[x]["model"] - reg["Global"][V]) < 1e-12
        if x == "Argo_A":
            obs = reg
        m.setdefault(
            x,
            dict(
                **ratio(reg["Global"][V], a),
                local_lag1=reg["Global"]["acf1"],
                regional=reg["Global"]["regional"],
            ),
        )
        m[x]["regions"] = {
            key: dict(**ratio(y[V], obs[key][V]), lag1=y["acf1"])
            for key, y in reg.items()
        }
    q = read(Q)["primary"]["1"]["pairs"]["B_mean-Argo"]
    for field in ("model", "reference"):
        x, y, z = q[field]
        assert abs(x - y - z) < 1e-10
    assert abs(q["skill"] - (1 - q["error"] / q["reference"][2])) < 1e-10
    assert abs(q["shares"][1] - q["gap"][2] / q["gap"][0]) < 1e-10
    bands = {}
    for r in csv.DictReader(B.open()):
        if [r[x] for x in "window domain fit method stat".split()] == [
            "matched",
            "Global",
            "mean",
            "box",
            "local",
        ]:
            data = {x: float(r[x]) for x in ("total", "fast", "inter", "slow")}
            assert abs(sum(data.values()) - 2 * data["total"]) < 2e-12
            bands.setdefault(r["scale"], {})[r["field"]] = data
    for v in bands.values():
        for key in ["L0", "L_control"]:
            v[key + "_vs_Argo"] = {b: ratio(n, v["Argo"][b]) for b, n in v[key].items()}
    seasons = [
        r
        for r in csv.DictReader(S.open())
        if r["group"] == "Global" and r["sst"] == "area" and r["support"] == "whole"
    ]
    assert len(seasons) == 3
    for r in seasons:
        assert math.isclose(float(r["S"]) / float(r["theta"]), float(r["ratio"]))
    return dict(
        sources=refs,
        units="variance and MSE K²; SD K; correlations, shares and skill dimensionless. Numerator model, denominator mapped Argo except SST/theta. No detrend.",
        contracts=read(Path("docs/a14_index.json"))["contracts"],
        M=m,
        Q=q,
        T=bands,
        S=seasons,
    )


def chart(name, title, labels, models, obs, legends, subtitle):
    fig, ax = plt.subplots(figsize=(8, 4.2))
    fig.subplots_adjust(left=0.12, right=0.96, bottom=0.22, top=0.76)
    fig.text(0.055, 0.91, title, fontsize=15, weight="bold", color="#143450")
    fig.text(0.055, 0.83, subtitle, fontsize=10)
    for i, (values, label, color) in enumerate(
        zip([obs, models], legends, ["#116760", "#cc5927"], strict=True)
    ):
        bars = ax.bar(
            [j + (i - 0.5) * 0.34 for j in range(len(labels))],
            values,
            width=0.32,
            color=color,
            label=label,
        )
        ax.bar_label(bars, fmt="%.4f", padding=3, fontsize=9)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_ylabel("Variance (K²)")
    ax.set_ylim(0, max(obs + models) * 1.24)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False)
    fig.savefig(D / (name + ".png"), dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    d = extract()
    save(D / "evidence.json", d)
    q = d["Q"]
    chart(
        "space",
        "The box mean hides missing spatial differences",
        ["Local", "Regional mean", "Departure"],
        q["model"],
        q["reference"],
        ["Mapped Argo", "B0 monthly proxy"],
        "Q120 · February 2008 – January 2013 · local = regional + departure",
    )
    t = d["T"]["1"]
    chart(
        "time",
        "Less absolute variance in every frequency band",
        ["Under 1 year", "1–7 years", "Over 7 years"],
        *[list(t[x].values())[1:] for x in ("L0", "Argo")],
        ["Mapped Argo", "L0 endpoints"],
        "Common extratropics · 2004–2018 · 1° local power · only two bins beyond seven years",
    )
    for x, y in d["M"].items():
        print(
            x,
            *(
                round(y[k], 6)
                for k in (
                    "model",
                    "regional",
                    "local_lag1",
                    "variance_ratio",
                    "sd_ratio",
                )
            ),
        )
    for name in d["M"]["B0"]["regions"]:
        print(
            name,
            *[
                round(d["M"][x]["regions"][name]["model"], 6)
                for x in ("Argo_A", "B0", "L0")
            ],
        )
    print(t, d["T"].keys())


def validate_index(index, docs):
    import re

    from a14 import DOCS

    original = read(Path("docs/a13_closure.json"))["rows"]
    assert len(original) == 20
    for new, old in zip(index["trace"], original, strict=True):
        assert new["section"] and all(
            new[k] == old[k]
            for k in (
                "finding",
                "owner",
                "disposition",
                "gate",
                "action",
                "missing",
                "wording",
            )
        )
    assert [r["finding"] for r in original if r["owner"] == "A14"] == [
        "F01",
        "F13",
        "F15",
        "F17",
    ]
    summary, spec, handoff, future = docs
    assert all(
        x in spec
        for x in (
            "F01",
            "F13",
            "F15",
            "F17",
            "A advances",
            "B includes",
            "B (thermal) full",
            "wet-pairs-v2",
            "core-only-v1",
        )
    )
    assert "Outcome B" in summary and "Next: E01" in summary
    for s in [summary, handoff, future]:
        assert "16.072239642825945" in s and "γ = 16 W" in s
    for p, s in zip(DOCS, docs, strict=True):
        n = None
        for line in s.splitlines():
            if line.startswith("|"):
                n = n or line.count("|")
                assert line.count("|") == n, (p, line)
            else:
                n = None
        for link in re.findall(r"\]\(([^)]+)\)", s):
            if not link.startswith("../runs/"):
                assert (p.parent / link).is_file(), link
    g = index["genealogy"]
    assert len({r["id"] for r in g}) == len(g) == 85
    numbered = {
        str(p)
        for p in Path("docs").glob("[asnov][0-9]*.md")
        if not p.name.startswith("a14_")
        and p.name[:3]
        <= {"a": "a13", "s": "s05", "n": "n04", "o": "o02", "v": "v04"}[p.name[0]]
    }
    assert numbered <= {r["report"] for r in g}
    assert all(all(r.values()) and Path(r["report"]).is_file() for r in g)
    q = index["quantitative"]
    for k, (a, b, v, sd, lag, reg) in q["M"].items():
        assert math.isclose(a / b, v) and math.isclose(sd**2, v)
        assert (
            f"| {k} | {a:.6f} | {v:.4f} | {sd:.4f} | {lag:.4f} | {reg:.8f} |" in summary
        )
    for field in ("model", "reference"):
        x, y, z = q["Q"][field]
        assert math.isclose(x, y + z)
    assert math.isclose(q["Q"]["skill"], 1 - q["Q"]["error"] / q["Q"]["reference"][2])
    for key in ("fast", "inter", "slow"):
        t = q["T"]["L0_vs_Argo"][key]
        assert ratio(t["model"], t["reference"]) == t
        assert t["model"] == q["T"]["L0"][key] and t["reference"] == q["T"]["Argo"][key]
    assert 0.6125 < 100 * 29 * 86400 / (1025 * 3990 * 100) < 0.6135


def check():
    import re

    from a14 import DOCS

    index = read(Path("docs/a14_index.json"))
    docs = [p.read_text() for p in DOCS]
    validate_index(index, docs)
    for p, s in zip(DOCS, docs, strict=True):
        for link in re.findall(r"\]\(([^)]+)\)", s):
            assert (p.parent / link).is_file()
    d = extract()
    assert d == read(D / "evidence.json")
    q = index["quantitative"]
    assert d["sources"] == q["sources"] and q["T"] == d["T"]["1"]
    for k, row in q["M"].items():
        assert row == [
            d["M"][k][x]
            for x in (
                "model",
                "reference",
                "variance_ratio",
                "sd_ratio",
                "local_lag1",
                "regional",
            )
        ]
    for k, v in q["Q"].items():
        assert d["Q"][k] == v
    for x, y in zip(q["S"], d["S"], strict=True):
        assert all(y[k] == v for k, v in x.items())
    for name in (
        "North",
        "South",
        "H_lt50",
        "H_50_150",
        "H_ge150",
        "Gulf_Stream",
        "Extension",
        "Kuroshio",
        "Agulhas",
        "fully_supported_interior",
        "support_boundary_adjacent",
    ):
        values = [d["M"][x]["regions"][name]["model"] for x in ("Argo_A", "B0", "L0")]
        assert " | ".join(f"{x:.6f}".lstrip("0") for x in values) in docs[0]
    extra = {}
    for path in ["runs/a05/analysis/channels.csv", "runs/a10/points.csv"]:
        assert checksum(path) == read(D / "declaration.json")["inputs"][path]
        extra[path] = checksum(path)
    c = {
        x["name"]: x
        for x in csv.DictReader(open("runs/a05/analysis/channels.csv"))
        if x["region"] == "Global"
    }
    for x in ("P24", "raw"):
        a, e, cov, total = [float(c[x][key]) for key in ("A", "E", "cov", "total")]
        assert math.isclose(a + e + 2 * cov, total) and f"{total * 1e6:.3f}" in docs[0]
    w = {
        x["case"]: float(x["ocean_net"])
        for x in csv.DictReader(open("runs/a10/points.csv"))
        if [x[k] for k in ("cut", "support", "equal", "scale", "mode")]
        == ["fractional_reference", "Q120", "False", "local", "all"]
    }
    assert abs(w["paired0"] - w["paired10"]) < 1e-10
    for k in ("raw0", "paired0"):
        assert f"{w[k]:.6f}".lstrip("0") in docs[0]
    for f in ["space", "time"]:
        im = plt.imread(D / (f + ".png"))
        assert im.shape[:2] == (588, 1120) and im.std() > 0
    save(
        D / "decision.json",
        dict(
            outcome="B",
            ready="E01 independent review with qualifications",
            next="E01",
            started=False,
            findings=len(index["trace"]),
            studies=len(index["genealogy"]),
            actions=["F01", "F13", "F15", "F17"],
            limitations="A13 restrictions retained; no physical promotion, ocean attribution or decadal validation",
            extra=extra,
            paired_work=w,
            documents={str(p): checksum(p) for p in DOCS},
        ),
    )
