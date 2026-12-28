"""Outer scores, generalization gaps and the frozen A05b screens."""

from collections import Counter, defaultdict

from a05c import B, D, p, read, table
from assess_a05b import decide

from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.pressure_span import check


def pool():
    data = defaultdict(dict)
    for j in range(5):
        for z in read(f"outer{j}", D):
            data[z["method"], z["region"], z["metric"]][j] = {
                k: float(v)
                for k, v in z.items()
                if k not in ("method", "region", "metric", "fold") and v
            }
    out = {}
    for (name, reg, metric), folds in data.items():
        assert len(folds) == 5
        for key in [*range(5), "all", *["omit" + str(i) for i in range(5)]]:
            m = Counter()
            for j in range(5):
                if key == j or (isinstance(key, str) and key != "omit" + str(j)):
                    m.update(folds[j])
            row = dict(
                method=name,
                region=reg,
                metric=metric,
                block=key,
                n=m["n"],
                **r.summary(m, m["n"]),
            )
            if m["count"]:
                row["pattern"] = m["patterns"] / m["count"]
            out[name, reg, metric, key] = row
    for z in read("scores", B):
        if z["method"] not in (*r.CONTROLS, "Nested"):
            continue
        row = out[
            z["method"],
            z["region"],
            z["metric"],
            int(z["block"]) if z["block"].isdigit() else z["block"],
        ]
        for k in ["skill", "variance", "target_var", "mse", "covariance", "bias"]:
            check(row[k], float(z[k]), rtol=1e-10, atol=1e-12)
    diff = []
    for (name, reg, metric, key), row in out.items():
        for ref in ["M1", "M0", "Nested", "M2", "T24", "T36", "T48"]:
            z = out[ref, reg, metric, key]
            row["vs_" + ref] = row["skill"] - z["skill"]
            if ref in ["M1", "M0", "Nested"]:
                row["ret_vs_" + ref] = row["retention"] - z["retention"]
                if reg == "Global" and metric in [
                    "A",
                    "sum",
                    "sum_14",
                    "thermal",
                    "thermal_14",
                ]:
                    record = dict(method=name, ref=ref, metric=metric, block=key)
                    for k in [
                        "variance",
                        "retention",
                        "sd_ratio",
                        "correlation",
                        "pattern",
                        "slope",
                        "covariance",
                        "bias",
                        "mse",
                    ]:
                        record[k] = row[k] - z[k]
                        record["fraction_" + k] = (
                            record[k] / z[k] if abs(z[k]) > 1e-12 else None
                        )
                    diff.append(record)
        if metric == "sum":
            for k in ["variance", "target_var", "error_var"]:
                row["AE_" + k] = (
                    row[k] - sum(out[name, reg, ch, key][k] for ch in ["A", "E"])
                ) / 2
            check(
                out[name, reg, "sum_14", key]["mse"],
                sum(out[name, reg, ch, key]["mse"] for ch in ["sum_12", "sum_24"]),
                atol=1e-14,
                rtol=0,
            )
    table(D / "amplitude.csv", diff)
    table(D / "scores.csv", list(out.values()))
    return out


def assess(out):
    gaps = []
    for z in read("selected", D):
        j = int(z["outer"])
        for k, metric in [
            ("contrast", "sum_14"),
            ("local", "sum"),
            ("thermal", "thermal"),
        ]:
            v = out[z["method"], "Global", metric, j]
            gaps.append(
                dict(
                    fold=j,
                    method=z["method"],
                    metric=metric,
                    inner=float(z[k]),
                    outer=v["skill"],
                    gap=v["skill"] - float(z[k]),
                    inner_gain=float(z["d" + k[0]]),
                    outer_gain=v["vs_M1"],
                    gain_gap=v["vs_M1"] - float(z["d" + k[0]]),
                    outer_slack=None if k == "contrast" else v["vs_M1"] + 0.01,
                )
            )
    table(D / "gaps.csv", gaps)
    # A05b called its primary Nested. Here Nested is the old comparator only.
    gates = decide(
        {
            ("Nested" if n == "Joint" else n, g, k, b): v
            for (n, g, k, b), v in out.items()
            if n != "Nested"
        }
    )

    def gain(ref="M1", metric="sum_14", reg="Global", block="all"):
        return out["Joint", reg, metric, block]["vs_" + ref]

    margins = dict(
        p72=gain() - 0.03,
        p24=gain("M0") - 0.02,
        matched=gain("T24"),
        local=gain(metric="sum") + 0.01,
        thermal=gain(metric="thermal") + 0.01,
        shifted=gain(metric="sum_shift_14"),
        hemispheres=min(gain(reg=h) for h in ["North", "South"]) + 0.01,
        beyond=min(gain(n) for n in ["M2", "T24", "T36", "T48"]) - 0.01,
        blocks=sum(gain(block=j) > 0 for j in range(5)) - 4,
        uniform_blocks=sum(gain("M2", block=j) > 0 for j in range(5)) - 4,
    )
    for k, v in margins.items():
        assert (v > 0 if k in ["matched", "shifted"] else v >= 0) == gates["gates"][k]
    if gates["outcome"] == "D":
        gates["outcome"] = "C"
    gates["margins"] = margins
    p.save(D / "decision.json", gates)
    print(gates)


if __name__ == "__main__":
    assess(pool())
