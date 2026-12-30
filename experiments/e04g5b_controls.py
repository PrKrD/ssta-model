"""Pre-coupling tests: actual wet graphs, independent RK stages and thermal modes."""

from pathlib import Path

import numpy as np
from e04g5a import (
    CACHE,
    HEMS,
    PHASES,
    REF,
    ROOT,
    admit,
    clock,
    digest,
    endpoint,
    read,
    save,
)
from e04g5a_limits import amplification
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

D = ROOT / "runs/e04g5b"
TARGETS = (0.125, 0.25, 0.30, 0.33, 0.375, 0.44, 0.50)


def history():
    p = Path("runs/scientific_analysis/v02_fixed_layer_baseline")
    products = read(p / "provenance.json")["products"]
    archive = {
        x["original_relative_path"]: x
        for x in read(
            Path(
                "runs/maintenance/m03_external_scientific_archival/archive_manifest.json"
            )
        )["files"]
        if x["repository"] == "ssta-model"
    }
    missing = []
    for k, v in products.items():
        if Path(k).is_file():
            assert digest(Path(k)) == v
        else:
            assert archive[k]["sha256"] == v
            missing.append(k)
    a = read(p / "definition.json")
    assert (
        digest(Path("configs/v02_fixed_layer_baseline.toml"))
        == a["configuration_sha256"]
    )
    for k, v in a["code_sha256"].items():
        assert digest(p / "execution_sources" / k) == v, k
    n = read(p / "developed_north.json")
    failure = read(p / "failure_diagnosis.json")["failures"][0]
    rows = [r for r in n["rows"] if r["scope"] == "Gulf Stream"]
    assert len(rows) == 29 and all(failure[k] == v for k, v in rows[10].items())
    assert len(missing) == 114 and not read(p / "developed_gate.json")["passed"]
    return dict(
        local=len(products) - len(missing),
        archived=len(missing),
        source=a["base_commit"],
        files=len(a["code_sha256"]),
        failure=failure,
        p99=[r["p99_K"] for r in rows],
        criteria=n["criteria"],
        geometry=a["geometry_identity"],
    )


def schedules(rs):
    tables = {}
    for h in HEMS:
        r = rs["L0", h]
        rate = float(r.grid.absolute_rate.max())
        for hours in (6, 12, 18, 24):
            rows = []
            for m in r.months[1:13]:
                t = clock(m, hours, rate)
                load = rate * t["dt"] / 2
                t["breakpoints"] = {
                    n: load / n
                    for n in range(1, 1 + int(np.ceil(load / 0.125)))
                    if 0.12 <= load / n <= 0.50
                }
                t["targets"] = {x: clock(m, hours, rate, x)["sub"] for x in TARGETS}
                rows.append(t)
            tables[f"{h}/{hours}"] = rows
    return tables


def modes(r):
    s = r.s
    g = s.geometry
    loss = g.area * s.gamma / s.rho_cp
    if not r.control:
        loss = loss + s.additional_mass_rate
    inv = diags(g.mass**-0.5)
    op = inv @ (g.matrix + diags(loss)) @ inv
    rates, vec = eigsh(
        op,
        k=3,
        which="LA",
        v0=np.random.default_rng(42).standard_normal(len(loss)),
        tol=1e-9,
    )
    assert np.max(np.linalg.norm(op @ vec - vec * rates, axis=0) / rates) < 1e-8
    # Native projection coefficients for modes normalised to unit peak K.
    coeff = vec * np.max(abs(vec / g.mass[:, None] ** 0.5), axis=0)
    weights = (
        coeff[g.mapping] * s.native_mass[:, None] / np.sqrt(g.mass[g.mapping, None])
    )
    a = np.zeros((3, np.prod(g.shape)))
    a[:, g.active] = weights.T
    np.savez_compressed(
        D / f"{r.h}-{r.control}.npz",
        weights=a,
        mode=g.expand(
            vec[:, -1] / np.sqrt(g.mass) / abs(vec[:, -1] / np.sqrt(g.mass)).max()
        ),
    )
    return dict(
        rates=rates.tolist(),
        decay={
            h: dict(
                exact=np.exp(-rates * h * 3600).tolist(),
                cn=amplification(rates * h * 3600).tolist(),
                day=(amplification(rates * h * 3600) ** (24 // h)).tolist(),
            )
            for h in (1, 3, 6, 12, 24)
        },
    )


def rk(g, t, donor, steps, duration):
    old = t.copy()
    dt = duration / steps
    lo, hi = t.min(), t.max()
    inner = ~g.open
    left, right = g.left[inner], g.right[inner]
    imports = exports = correction = 0.0
    previous = None
    switches = 0
    worst = 0.0
    for j in range(steps):
        start = t
        for k in (j, j + 1):
            boundary = donor(k / steps)
            inflow = boundary[g.outward < 0]
            lo, hi = min(lo, inflow.min()), max(hi, inflow.max())
            q = g.reconstructed_faces(t, (boundary,))
            low, high = np.minimum(t[left], t[right]), np.maximum(t[left], t[right])
            worst = max(
                worst, float((low - q[inner]).max()), float((q[inner] - high).max())
            )
            if worst > 2e-11:
                raise ValueError("Invalid trace")
            limited = q[inner] == t[g.donor[inner]]
            if previous is not None:
                switches += int(np.sum(limited != previous))
            previous = limited
            rhs, b = g._rhs_from_faces(t, q)
            imports += dt / 2 * np.sum(np.maximum(-g.outward, 0) * q[g.open])
            exports += dt / 2 * np.sum(np.maximum(g.outward, 0) * q[g.open])
            correction += dt / 2 * b["divergence_correction_K_m3_s"]
            t = t + dt * rhs
            if not (t.min() >= lo - 2e-11 and t.max() <= hi + 2e-11):
                raise ValueError("Euler envelope")
        t = 0.5 * start + 0.5 * t
        if not (t.min() >= lo - 2e-11 and t.max() <= hi + 2e-11):
            raise ValueError("RK envelope")
    change = g.volume * (t - old)
    err = abs(change.sum() - imports + exports - correction) / max(
        1.0, abs(change).sum(), abs(imports), abs(exports), abs(correction)
    )
    if not err <= 1e-10:
        raise ValueError("Content")
    gradient = t[left] - t[right]
    return t, dict(
        closure=float(err),
        peak=float(abs(t).max()),
        tv=float(abs(gradient).sum()),
        gradient=float(np.mean(gradient**2) ** 0.5),
        switches=switches,
        trace=worst,
        import_K_m3=float(imports),
        export_K_m3=float(exports),
        variance=float(np.average(t**2, weights=g.volume)),
    )


def screen(r):
    g = r.item["grid"]
    y, x = np.unravel_index(g.active, g.shape)
    lat, lon = r.data["latitude"][y], r.data["longitude"][x]
    wave = np.sin(np.deg2rad(3 * lon)) * np.cos(np.deg2rad(lat))
    j = np.argmax(g.absolute_rate)

    def distance(i):
        return (y - y[i]) ** 2 + np.minimum(
            abs(x - x[i]), g.shape[1] - abs(x - x[i])
        ) ** 2

    pulse = np.exp(-distance(j) / 4)
    other = (
        np.argmin((lat - 33) ** 2 + (lon - 137) ** 2)
        if r.h == "north"
        else np.argmax(abs(lat))
    )
    signed = pulse - np.exp(-distance(other) / 4)
    developed = endpoint(REF / "L0" / r.h / "2008-07/states.nc").ravel()[g.active]
    result = {}
    for name, t in dict(
        constant=np.ones_like(wave),
        wave=wave,
        front=np.sign(wave),
        pulse=pulse,
        signed=signed,
        developed=developed,
    ).items():

        def donor(f, name=name):
            return np.full_like(
                g.outward,
                1.0
                if name == "constant"
                else 0.0
                if name in ("pulse", "signed")
                else 2 * f - 1,
            )

        rows = {}
        for target in TARGETS:
            n = int(np.ceil(172800 / (target / g.absolute_rate.max())))
            if n in rows:
                rows[n]["targets"].append(target)
                continue
            u, b = rk(g, t, donor, n, 172800)
            if name == "constant":
                np.testing.assert_array_equal(t, u)
            if target == 0.125:
                fine = u
            if target == 0.25:
                ref, log = g.advance(
                    t, 172800, lambda sec: (donor(sec / 172800),), "muscl", cfl=0.25
                )
                np.testing.assert_allclose(ref, u, rtol=0, atol=2e-13)
            if name == "pulse":
                w = u * g.volume
                centre = np.average(np.stack([x, y]), axis=1, weights=w)
                if target == 0.125:
                    origin = centre
                b.update(
                    displacement_cells=float(np.linalg.norm(centre - origin)),
                    width_cells=float(
                        np.sqrt(
                            np.average(
                                (x - centre[0]) ** 2 + (y - centre[1]) ** 2, weights=w
                            )
                        )
                    ),
                )
            if name == "front":
                b["transition_cells"] = int((abs(u) < 0.9).sum())
            rates = [
                float(a.max() * 172800 / n)
                for a in (
                    g.absolute_rate,
                    g.inward_rate,
                    g.absolute_rate - g.inward_rate,
                )
            ]
            rows[n] = dict(
                b,
                targets=[target],
                cfl=rates,
                exceeds=rates[0] > 0.25,
                rms=float(np.average((u - fine) ** 2, weights=g.volume) ** 0.5),
                maximum=float(abs(u - fine).max()),
            )
        result[name] = rows
        print(r.h, name, flush=True)
    return result


if __name__ == "__main__":
    v = history()
    a, rs, _ = admit(CACHE)
    result = dict(history=v, clocks=schedules(rs), modes={}, tests={})
    for h in HEMS:
        for p in PHASES:
            result["modes"][p + "/" + h] = modes(rs[p, h])
        result["tests"][h] = screen(rs["L0", h])
    a.verify()
    save(D / "controls.json", result)
