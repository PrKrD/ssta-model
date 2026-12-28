"""A04c: frozen input chain and bounded regional driver."""

import argparse
import resource
import shutil
import subprocess
import time
import tomllib
from pathlib import Path

import a03
import numpy as np
from analyse_a04b import table

from ssta_model.analysis import connectivity_pair as p
from ssta_model.analysis import regional_case as case
from ssta_model.analysis import regional_mesh as rm
from ssta_model.analysis import regional_response as rr
from ssta_model.analysis import regional_step as rs
from ssta_model.data.prepare import checksum

BASE = Path("runs/a04c")
CONFIG = Path("configs/a04c.toml")


def freeze():
    plan = tomllib.loads(CONFIG.read_text())
    b = Path("runs/a04b")
    seal = b / "completion.json"
    assert checksum(seal) == plan["predecessor"]
    prev = p.read(seal)
    assert (
        prev["published"]
        == plan["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    assert prev["verified_remote_main"] == plan["base"]
    assert (
        checksum(b / "declaration.json")
        == prev["products"][str(b / "declaration.json")][0]
    )
    inputs = p.read(b / "declaration.json")["inputs"]
    for k, (old, new) in prev["authorized_live_changes"].items():
        assert inputs[k] == old
        inputs[k] = new
    inputs.update(prev["source"])
    inputs.update({k: v[0] for k, v in prev["products"].items()})
    inputs[str(seal)] = checksum(seal)
    inputs[str(CONFIG)] = checksum(CONFIG)
    a03.verify(inputs)
    BASE.mkdir()
    p.save(
        BASE / "declaration.json",
        dict(
            plan=plan,
            inputs=inputs,
            free=shutil.disk_usage(".").free,
            preflight="clean main == remote before A04c additions",
        ),
    )
    print(checksum(BASE / "declaration.json"))


DEC = BASE / "declaration.json"


def inputs():
    assert (
        checksum(DEC)
        == "390e4c71555ed07c9a1e44058c8a2e52855497a51e06cbfbab82b850d4245673"
    )
    return p.read(DEC)["inputs"]


def sample(z, x, t):
    y = rs.restrict(z, x)
    within = z.v @ ((x - y[z.group]) ** 2)
    rm.verify(z.v @ (x * x) - z.pv @ (y * y), within, z.v @ (x * x))
    e = z.e
    a = e.both
    jump = x[e.i[a]] - x[e.j[a]]
    return y, dict(
        day=t / 2,
        content=z.v @ x,
        E=z.v @ (x * x) / 2,
        within=within / z.v.sum(),
        jump=np.sqrt(np.mean(jump**2)),
        gradient=np.sqrt(np.mean((1e5 * jump / e.distance[a]) ** 2)),
    )


def execute(z, c, m, k, t, folder, bench):
    start = time.perf_counter()
    s = rs.Stepper(z, c, t)
    x = c.hist[0, z.par]
    if k in c.grids:
        grid = c.grids[k]
        b = c.control[0]
        bc = (b[grid.native_left[grid.open]] + b[grid.native_right[grid.open]]) / 2
        r = grid.rhs_numpy(c.hist[0, grid.active], (bc,))[0]
        np.testing.assert_allclose(
            s.adv(x, 0)[0][np.searchsorted(z.ids, z.ci)],
            r[np.searchsorted(grid.active, z.ci)],
            atol=1e-18,
            rtol=1e-12,
        )
    nodes = np.searchsorted(z.ids, m.node.values)
    np.testing.assert_array_equal(z.ids[nodes], m.node)
    y, row = sample(z, x, 0)
    rm.verify(y, c.hist[0, z.ids], abs(y))
    series = [y[nodes]]
    stats = [row]
    ledger = []
    for i in range(1 if bench else 56):
        for j in range(t):
            x, record = s.advance(x, i * rs.HALF + j * s.dt)
            ledger.append(record)
        y, row = sample(z, x, i + 1)
        series.append(y[nodes])
        stats.append(row)
        if k == "legacy":
            diff = y - c.hist[i + 1, z.ids]
            row.update(
                domain_rms=np.sqrt(z.v @ (diff * diff) / z.v.sum()),
                domain_max=abs(diff).max(),
            )
    for key, col in [("E", "E"), ("T", "content")]:
        rm.verify(
            stats[-1][col] - stats[0][col],
            sum(a[key + "_delta"] for a in ledger),
            abs(stats[-1][col]) + abs(stats[0][col]),
        )
    info = dict(
        seconds=time.perf_counter() - start,
        dt=s.dt,
        n=s.count,
        sub=s.sub,
        cfl=s.cfl,
        stiff=s.stiff,
        linear=s.linear,
        face=s.bound,
        cells=len(x),
        cut=z.e.cut.sum(),
        real=z.e.real.sum(),
        diff_cut=z.g.cut.sum(),
        speed=np.percentile(z.e.speed, [0, 50, 95, 100]).tolist(),
        rates=np.percentile(z.rate * s.sub, [0, 50, 95, 100]).tolist(),
        closure={k: max(a[k + "_scaled"] for a in ledger) for k in ("T", "E")},
    )
    if not bench:
        folder.mkdir()
        np.savez_compressed(folder / "sample.npz", q=series, final=y, ids=z.ids)
        table(folder / "budget.csv", ledger)
        table(folder / "native.csv", stats)
    return np.array(series), info


def source():
    files = [
        Path(__file__),
        *sorted(Path("src/ssta_model/analysis").glob("regional_*.py")),
    ]
    return {str(f): checksum(f) for f in files}


def audit(folder):
    meta = p.read(folder / "receipt.json")
    assert meta["source"] == source()
    a03.verify(meta["files"])


def run(stage):
    start = time.perf_counter()
    data = inputs()
    a03.verify(data)
    if stage != "bench":
        audit(BASE / "bench")
    if stage == "science":
        audit(BASE / "recover")
    c, n, m = case.load(data)
    out = BASE / stage
    out.mkdir()
    detail = {}
    records = {}
    distinct = []
    bench = stage == "bench"
    for h in [600, 900]:
        history = c.hist[:, m.node.values]
        for k in ["legacy"] if stage == "recover" else ["parent", "linear", "shear"]:
            z = rm.mesh(c, n, h, k)
            if k == "linear":
                primary = z.info["internal"]
            if k == "shear":
                distinct.append(
                    np.linalg.norm(primary - z.info["internal"])
                    / np.linalg.norm(primary)
                )
            if z.info:
                np.savez_compressed(out / f"{h}_{k}.npz", **z.info, ci=z.ci)
            for t in [1] if stage != "science" else [1, 2]:
                name = f"{h}_{k}_{t}"
                folder = out / name
                x, info = execute(z, c, m, k, t, folder, bench)
                if not bench:
                    if k == "parent":
                        if t == 1:
                            refs = {}
                        refs[t] = x
                    rows = rr.compare(
                        m, x, history if k in ("legacy", "parent") else refs[t]
                    )
                    if k == "legacy":
                        info["recovery"] = rr.recovery(z, c, m, x, rows)
                    if t == 1:
                        base = x
                    else:
                        table(folder / "time.csv", rr.compare(m, x, base))
                    table(folder / "metrics.csv", rows)
                    records[h, k, t] = rows[0]
                detail[name] = info
                print(name, info["seconds"], info["closure"], flush=True)
    if stage == "science":
        p.save(out / "decision.json", rr.decision(records, min(distinct)))
    a03.verify(data)
    p.save(
        out / "receipt.json",
        dict(
            source=source(),
            runs=detail,
            distinct=distinct,
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(f): checksum(f) for f in out.rglob("*") if f.is_file()},
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["freeze", "bench", "recover", "science"])
    args = parser.parse_args()
    assert __debug__ and shutil.disk_usage(".").free > 22e9
    if args.stage == "freeze":
        freeze()
    else:
        run(args.stage)
