"""Reset tests on accepted-input geometry; modified operators are diagnostics only."""

import sys
from functools import partial

import numpy as np
import xarray as xr
from e04g5b import CACHE, Experiment, admit, endpoint, experimental_advance, save
from e04g5b_compare import D, folder, grid
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from ssta_model.analysis.refinement import difference_statistics
from ssta_model.core.coupling import supported_heating
from ssta_model.core.preview import MonthlyInflow

OUT = D.parent / "e04g5c"


def states(tag):
    with xr.open_dataset(folder(tag, "north", "2009-01") / "states.nc") as ds:
        return ds.temperature_anomaly.values


def diagnose(placement=False):
    a, rs, _ = admit(CACHE)
    r = rs["L0", "north"]
    exp = Experiment("D")
    exp.identity()
    exp.trial(r)
    s, g = r.s, r.grid
    geom = s.geometry
    data, masks = grid("north")
    area = data["area"]
    mask = masks["Gulf Stream"]
    fine = states("n06125")
    daily = states("n24500")
    err = daily[-1] - fine[-1]
    y, x = np.unravel_index(np.argmax(np.where(mask, abs(err), -1)), mask.shape)
    at = (int(y), int(x))
    index = np.ravel_multi_index(at, mask.shape)
    flux = [
        (int(i), int(g.axis[i]), float(g.flux[i]), bool(g.native_left[i] == index))
        for i in np.flatnonzero((g.native_left == index) | (g.native_right == index))
    ]
    atm, ek = r.forcing_provider(12)
    ek, _ = supported_heating(
        ek, data["active"], r.data.get("ekman_mean_gradient_support_fraction")
    )
    q = atm + ek
    u = geom.reduce(fine[-1], s.native_mass) / geom.mass
    diff = geom.expand(-geom.exchange(u) / geom.mass) * 86400
    stencil = []
    for j in range(y - 1, y + 2):
        for i in range(x - 1, x + 2):
            stencil.append(
                [
                    float(z[j, i])
                    for z in [
                        fine[-1],
                        err,
                        data["H"],
                        area * data["H"],
                        s.additional_rate * 86400,
                        diff,
                        atm,
                        ek,
                        86400 * s.gamma / (s.rho_cp * data["H"]),
                    ]
                ]
            )
    result = dict(
        cell=at,
        lat=float(data["latitude"][y]),
        lon=float(data["longitude"][x]),
        faces=flux,
        stencil=stencil,
        open_distance_cells=float(
            np.min(
                np.hypot(
                    *(
                        np.array(np.unravel_index(g.active[g.open_cell], mask.shape))
                        - np.array(at)[:, None]
                    )
                )
            )
        ),
        days={},
    )

    def donors(tag):
        return MonthlyInflow(
            g,
            *[
                endpoint(folder(tag, "north", m, "L_control") / "states.nc")
                for m in ["2008-12", "2009-01"]
            ],
        )

    fixed = donors("n06125")
    factors = {}

    def thermal(t, h, omit):
        dt = h * 3600
        key = (h, omit if omit in ("diffusion", "surface", "obduction") else None)
        if key not in factors:
            loss = (geom.area * s.gamma / s.rho_cp) * (
                omit != "surface"
            ) + s.additional_mass_rate * (omit != "obduction")
            k = geom.matrix * (omit != "diffusion") + diags(loss)
            factors[key] = (k, splu((diags(geom.mass) + dt / 2 * k).tocsc()))
        k, lu = factors[key]
        old = geom.reduce(t, s.native_mass) / geom.mass
        src = geom.reduce(q, s.native_area) / s.rho_cp if omit != "source" else 0
        return geom.expand(lu.solve(geom.mass * old + dt * (src - 0.5 * (k @ old))))

    for day in [30] if placement else [0, 14, 25, 28, 30]:
        start = fine[day * 4]

        def advance(
            t=start,
            h=24,
            target=0.50,
            omit=None,
            sub=1,
            bracket=fixed,
            order="ABA",
            matched=False,
        ):
            if matched:
                # Fix all A steps to two hours, even where an 11-step day fits.
                def uniform(t, duration, boundary, method, *, cfl):
                    assert duration % 7200 == 0 and cfl == 0.25
                    out, info = g._advance_steps(
                        t, duration, boundary, method, 0.0, int(duration / 7200)
                    )
                    assert info["max_absolute_face_CFL"] <= 0.5
                    return out, info

                g.advance = uniform
            else:
                g.advance = partial(experimental_advance, g, target)
            offset = day * 86400
            for _ in range(24 // h):
                stages = (
                    zip("ABABA", [4, 12, 16, 12, 4], strict=True)
                    if order == "Q4"
                    else [(op, h / order.count(op)) for op in order]
                )
                for op, hours in stages:
                    if op == "A":
                        t, _ = bracket.substep(
                            t,
                            None,
                            None,
                            None,
                            hours * 3600,
                            offset=offset,
                            month_duration=31 * 86400,
                            final=False,
                        )
                        offset += hours * 3600
                    else:
                        for _ in range(sub):
                            t = thermal(t, hours / sub, omit)
            return t

        def record(t):
            return dict(cell=float(t[at]), **difference_statistics(t, area, mask))

        ref = fine[4 * (day + 1)]
        if placement:
            result["days"]["31"] = {
                name + str(fixed_step): record(
                    advance(order=name, matched=fixed_step) - ref
                )
                for name in ("BAB", "Q4", "ABA")
                for fixed_step in (True, False)
            }
            break
        base = advance()
        half = advance(h=12)
        rows = dict(
            accumulated=record(daily[day + 1] - ref),
            reset=record(base - ref),
            half=record(half - ref),
            placement_and_CN=record(base - half),
            transport=record(advance(h=6, target=0.25) - ref),
            one_hour_RK=record(advance(target=0.25) - advance(h=6, target=0.25)),
            CN_refinement=record(base - advance(sub=4)),
            donor=record(advance(bracket=donors("n24500")) - base),
        )
        np.testing.assert_allclose(
            advance(daily[day], bracket=donors("n24500")),
            daily[day + 1],
            atol=2e-12,
            rtol=0,
        )
        if day == 30:
            for name in ["source", "diffusion", "surface", "obduction"]:
                rows["without_" + name] = record(
                    advance(omit=name) - advance(h=12, omit=name)
                )
            rows["BA_minus_AB"] = record(advance(order="BA") - advance(order="AB"))
            rows["thermal_only"] = record(
                thermal(start, 24, None) - thermal(thermal(start, 12, None), 12, None)
            )
            rows["BAB"] = record(advance(order="BAB") - ref)
        result["days"][str(day + 1)] = rows
        print(
            day + 1,
            {k: round(v["cell"] * 1000, 6) for k, v in rows.items()},
            flush=True,
        )
    a.verify()
    save(OUT / ("placement.json" if placement else "diagnosis.json"), result)


if __name__ == "__main__":
    diagnose("--placement" in sys.argv)
