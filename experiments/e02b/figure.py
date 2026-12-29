"""Render the documentation chart from compact distributions; no model inputs."""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def render(path, output):
    j = json.loads(path.read_bytes())
    plt.rcParams.update(
        {"svg.hashsalt": "E02b", "svg.fonttype": "none", "font.size": 10}
    )
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    a, b, c, d = axes.flat
    labels = ["6×12", "36×180", "72×360", "141×720"]
    grids = [j["grids"][name.replace("×", "x")] for name in labels]
    x = np.arange(len(labels))
    colors = ["#126369", "#bb4b25"]
    for i, k in enumerate(("numpy", "c")):
        offset = (i - 0.5) * 0.24
        for axis, suffix in ((a, "rhs"), (b, "probe")):
            m, _, lo, hi = np.array(
                [g["cases"]["synthetic"]["ms"][k + "_" + suffix] for g in grids]
            ).T
            axis.errorbar(
                x + offset,
                m,
                yerr=[m - lo, hi - m],
                fmt="o",
                capsize=4,
                color=colors[i],
                label=k.upper() if i else "NumPy",
            )
        p = j["portable"][k]["pct"]
        c.barh(np.arange(len(p)) + offset, list(p.values()), 0.24, color=colors[i])
    for axis, label in ((a, "Single RHS"), (b, "SSPRK2 step with cell diagnostics")):
        axis.set(
            title=label,
            yscale="log",
            ylabel="Wall time (ms, log scale)",
            xticks=x,
            xticklabels=labels,
        )
    a.legend(frameon=False)
    c.set(
        yticks=np.arange(len(p)),
        yticklabels=list(p),
        xlabel="Share of profiled wall (%)",
        title="Portable pair · exclusive",
    )
    c.invert_yaxis()
    d.bar(x, [g["peak"] / 2**20 for g in grids], color="#365579")
    d.set(
        xticks=x,
        xticklabels=labels,
        ylabel="Worker high water (MiB)",
        title="Synthetic worker · both backends",
    )
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="x" if axis is c else "y", alpha=0.22)
    fig.suptitle("E02b    /    Manufactured scales · median and range of five calls")
    fig.savefig(output, format="svg", metadata={"Date": None})
    plt.close(fig)
    svg = Path(output)
    svg.write_text(
        "\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n"
    )


if __name__ == "__main__":
    render(Path(sys.argv[1]), sys.argv[2])
