"""Lost increments: fixed-field replay is not a new coupled trajectory."""

import numpy as np
import xarray as xr
from e04g3_bench import REF, admit, save
from e04g4a_profile import fields
from e04g4b import CACHE, D, Kernel

from ssta_model.monthly import supported_heating
from ssta_model.monthly_audit import endpoint


def losses(pairs, lat):
    count = lost = 0
    worst = 0.0
    bands = np.zeros(3, int)
    signed = 0.0
    for a, b in pairs:
        increment = b - a
        initial = a.astype("f4")
        final = (initial.astype(float) + increment).astype("f4")
        mask = increment != 0
        missed = mask & (initial == final)
        count += int(mask.sum())
        lost += int(missed.sum())
        bands += np.histogram(abs(lat[missed]), [0, 45, 70, 91])[0]
        worst = max(worst, float(np.max(abs(increment[missed]), initial=0)))
        signed += float((final.astype(float) - initial - increment)[mask].sum())
    return dict(
        nonzero=count,
        lost=lost,
        bands=bands.tolist(),
        max_lost_K=worst,
        bias_K=signed / max(count, 1),
    )


def replay(r):
    g = r.grid
    state, b = fields(r)
    wet = r.data["active"]
    latitude = np.broadcast_to(r.data["latitude"][:, None], wet.shape)
    lat = latitude[wet]
    fields64 = []
    previous = np.zeros(len(lat))
    for month in r.months[1:13]:
        new = endpoint(REF / "L0" / r.h / str(month) / "states.nc")[wet]
        fields64.append((previous, new))
        previous = new
    with xr.open_dataset(REF / "L0" / r.h / "2008-02/states.nc") as ds:
        feb = ds.temperature_anomaly.values[:, wet]
    intervals = list(zip(feb[:-1], feb[1:], strict=True))
    out = dict(month=losses(fields64, lat), completed=losses(intervals, lat))

    def drift(pairs):
        low = np.zeros_like(previous, dtype="f4")
        rem = low.copy()
        plain = low.copy()
        for before, after in pairs:
            inc = after - before
            new = low.astype(float) + rem + inc
            low = new.astype("f4")
            rem = (new - low).astype("f4")
            plain = (plain.astype(float) + inc).astype("f4")
        return [
            float(np.sqrt(np.mean((t - after) ** 2)))
            for t in (plain, low.astype(float) + rem)
        ]

    out["monthly_replay_rms_K"] = drift(fields64)
    out["February_replay_rms_K"] = drift(intervals)
    # First March A, B and second A with fixed February boundary as a probe.
    a, _ = g.step(state, 21600.0, lambda _: (b,))
    atm, ek = r.forcing_provider(2)
    heat = (
        atm
        + supported_heating(
            ek, wet, r.data.get("ekman_mean_gradient_support_fraction")
        )[0]
    )
    z, _ = r.s.step(a, heat, 43200.0)
    end, _ = g.step(z, 21600.0, lambda _: (b,))
    for key, left, right in (("A", state, a), ("B", a, z), ("ABA", state, end)):
        out[key] = losses([(left[wet], right[wet])], lat)
    # Resident single SSP-RK2 work and rounded input copies; independent wide replay.
    t = state.ravel()[g.active]
    n, m = len(t), len(g.flux)
    result = {}
    for kind in ("wide", "packed"):
        k = Kernel(D, kind, g.kernel)
        typ = np.float32 if kind == "packed" else np.float64
        x = t.astype(typ)
        sx, sy, rate = [np.empty_like(x) for _ in range(3)]
        q = np.empty(m, typ)
        vol = g.volume.astype(typ)
        flux = g.flux.astype(typ)
        boundary = b.astype(typ)
        bins = np.empty(2 * n)

        def advance(x):
            k(
                n,
                m,
                x,
                vol,
                flux,
                g.left,
                g.right,
                *g.slope_neighbours,
                g.slope_x,
                g.slope_y,
                g.axis,
                g.boundary_index,
                boundary,
                sx,
                sy,
                q,
                rate,
                bins=bins,
                east_count=g.east_count,
            )
            inc = typ(3600) * rate
            y = x + inc
            if y.dtype != typ:
                raise TypeError("Unexpected promotion")
            return y, inc

        pairs = []
        missed = nonzero = 0
        for j in range(6):
            stage, i = advance(x)
            other, second = advance(stage)
            if kind == "wide":
                pairs.extend([(x, stage), (stage, other)])
            for before, after, inc in [(x, stage, i), (stage, other, second)]:
                nonzero += int((inc != 0).sum())
                missed += int(((inc != 0) & (before == after)).sum())
            x = typ(0.5) * x + typ(0.5) * other
        if kind == "wide":
            out["Euler"] = losses(pairs, latitude.ravel()[g.active])
            np.testing.assert_array_equal(x, a.ravel()[g.active])
        err = x.astype(float) - a.ravel()[g.active]
        result[kind] = dict(
            lost=missed,
            count=nonzero,
            max_K=float(max(abs(err))),
            bias_K=float(np.average(err, weights=g.volume)),
            rms_K=float(np.sqrt(np.average(err**2, weights=g.volume))),
        )
    out["RK"] = result
    return out


if __name__ == "__main__":
    a, rs, _ = admit(CACHE)
    result = {h: replay(rs["L0", h]) for h in ("north", "south")}
    a.verify()
    save(D / "updates.json", result)
