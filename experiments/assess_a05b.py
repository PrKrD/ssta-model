"""Pool sums, never concatenate held blocks for filtering."""

from collections import Counter, defaultdict

from a05b import D, p
from analyse_a05 import table
from assess_a05 import read

from ssta_model.analysis.pressure_ridge import summary
from ssta_model.analysis.pressure_span import check


def pool():
    data = defaultdict(lambda: defaultdict(Counter))
    for file in ["outer", "north_thermal", "south_thermal"]:
        for z in read(file, D):
            j = int(z["fold"])
            m = data[z["method"], z["region"], z["metric"]][j]
            m.update(
                {
                    k: float(v)
                    for k, v in z.items()
                    if k not in ["fold", "method", "region", "metric", "n"] and v
                }
            )
            m["n"] = int(z["n"])
    out = {}
    for (name, reg, metric), folds in data.items():
        assert len(folds) == 5
        for key in [*range(5), "all", *["omit" + str(i) for i in range(5)]]:
            if reg not in ("Global", "North", "South") and str(key).startswith("omit"):
                continue
            m = Counter()
            for j in range(5):
                if key == j or (isinstance(key, str) and key != "omit" + str(j)):
                    m.update(folds[j])
            n = m["n"]
            row = dict(
                method=name, region=reg, metric=metric, block=key, n=n, **summary(m, n)
            )
            if m["count"]:
                row["pattern"] = m["pattern"] / m["count"]
            out[name, reg, metric, key] = row
    for (name, reg, metric, key), row in out.items():
        for baseline in ["M1", "T24", "M0", "M2"]:
            row["vs_" + baseline] = (
                row["skill"] - out[baseline, reg, metric, key]["skill"]
            )
        if metric == "sum":
            for col in ["variance", "target_var", "error_var"]:
                row["AE_" + col] = (
                    row[col] - sum(out[name, reg, ch, key][col] for ch in ["A", "E"])
                ) / 2
            check(
                row["mse"],
                sum(out[name, reg, k, key]["mse"] for k in ["sum_12", "sum_24"])
                + row["mse"]
                - out[name, reg, "sum_14", key]["mse"],
                atol=1e-14,
                rtol=0,
            )
    for z in read("validation"):
        if z["k"] not in ("24", "72"):
            continue
        k = (
            "M0" if z["k"] == "24" else "M1",
            z["region"],
            z["channel"],
            "all" if z["fold"] == "5" else int(z["fold"]),
        )
        check(out[k]["skill"], float(z["held"]), rtol=1e-10, atol=1e-12)
    table(D / "scores.csv", list(out.values()))
    return out


def decide(out):
    def score(name, metric="sum_14", reg="Global", block="all"):
        return float(out[name, reg, metric, block]["skill"])

    def screens(name):
        def gain(other="M1", **kw):
            return score(name, **kw) - score(other, **kw)

        return dict(
            p72=gain() >= 0.03,
            p24=gain("M0") >= 0.02,
            local=gain(metric="sum") >= -0.01,
            thermal=gain(metric="thermal") >= -0.01,
            blocks=sum(gain(block=j) > 0 for j in range(5)) >= 4,
            shifted=gain(metric="sum_shift_14") > 0,
            hemispheres=min(gain(reg=h) for h in ["North", "South"]) >= -0.01,
        )

    simple = ["M2", "T24", "T36", "T48"]
    gates = screens("Nested")
    gates.update(
        matched=score("Nested") > score("T24"),
        beyond=score("Nested") - max(map(score, simple)) >= 0.01,
        uniform_blocks=sum(
            score("Nested", block=j) > score("M2", block=j) for j in range(5)
        )
        >= 4,
    )
    controls = {n: screens(n) for n in simple}
    if all(gates.values()):
        answer = "A"
    elif any(
        all(v.values()) and score(n) >= score("Nested") - 0.01
        for n, v in controls.items()
    ):
        answer = "B"
    elif (gates["p72"] and gates["p24"]) or score("Nested") >= 0.8:
        answer = "D"
    else:
        answer = "C"
    return dict(outcome=answer, gates=gates, controls=controls)


if __name__ == "__main__":
    decision = decide(pool())
    print(decision)
    p.save(D / "decision.json", decision)
