"""Cross-check mass closure, draw-level calendar work and retained source identities."""

import numpy as np
from a10 import D, read, save
from baseline_a10 import ec, er, es, inputs

from ssta_model.analysis import ecco_pairing as ep


def check():
    n, m = inputs()
    hashes = read(D / "declaration.json")["inputs"]
    objects = read(er.RECEIPT)["objects"]
    assert (
        objects == read(er.RECEIPT.with_name("receipt-1129.json"))["objects"]
        and len(objects) == 363
    )
    for o in objects:
        assert hashes[str(er.RAW / (o["name"] + ".nc"))] == o["verification"]["sha256"]
    result = {}
    for i, cut in enumerate(er.CUTS):
        d = n.isel(cut=i)
        z = np.load(D / (cut + ".npz"))
        h = d.h.values
        es.gate(h, d.reference_h.values * (1 + d.eta.values / d.depth.values), h)
        for k in ["diff_top", "implicit_top"]:
            assert not d[k].values.any()
        for c in ["0", "10"]:
            heat = z["heat" + c]
            v = z["volume" + c]
            for state, flux in [(z["content" + c], heat), (h, v)]:
                es.gate(
                    np.diff(state, axis=0),
                    flux.sum(-1) * ec.DT[:, None],
                    abs(flux).sum(-1) * ec.DT[:, None],
                )
            expected = (
                (
                    d.lower_advection.values / er.RHO_CP
                    - (ep.midpoint(z["state" + c]) + int(c)) * v[..., 1]
                )
                * ec.DT[:, None]
                / ep.midpoint(h)
            )
            es.gate(expected, z["paired" + c][..., 1], abs(expected))
        native = er.gates(
            dict(
                heat_residual=z["heat0"][..., 7], volume_residual=z["volume0"][..., 7]
            ),
            d.area.values,
        )
        result[cut] = {k: max(y) for k, y in native.items()}
    z = np.load(D / (er.CUTS[0] + ".npz"))
    state = m.ECCO.values[0]
    inc = np.einsum("cn,tnp->tcp", m.ecco_map.values[0], z["paired0"])
    w = m.area.values / m.area.values.sum()
    # Independently derive February mismatch from each intact pair of year boundaries.
    yearly = []
    for idx, n1, n2 in ep.samples():
        x, j = ep.fit(state, inc, ec.DT, idx, True)
        start = idx[::12]
        expected = (state[start + 12] - state[start]).mean(0)
        es.gate(j[::12, :, -1], expected, 1)
        es.gate(j[ec.ALL % 12 != 0, :, -1], 0, 1)
        for key, t, terms in [("ECCO", state, inc), ("B0", m.B0.values, m.B0_I.values)]:
            x, j = ep.fit(t, terms, ec.DT, idx)
            for scale, (y, a) in ec.scales(x, w).items():
                s = ec.scales(j, w)[scale][0]
                u = ep.groups(s, key == "B0")[2] * ep.midpoint(y)[..., None]
                used = np.bincount(idx, minlength=60)
                signed = np.einsum("tcp,c->tp", u, a) * used[:, None] / 60
                bound = np.einsum("tcp,c->tp", abs(u), a) * used[:, None] / 60
                r = ep.metrics(y, s, a, ec.DT, idx, key == "B0")
                es.gate(bound.sum(), r["bound"], 1)
                es.gate(bound[::12].sum(), r["feb"], 1)
                yearly.append(
                    [
                        *start // 12,
                        n1,
                        n2,
                        int(key == "B0"),
                        int(scale == "regional"),
                        *signed.ravel(),
                        *bound.ravel(),
                    ]
                )
    with (D / "draw_calendar.npz").open("xb") as f:
        np.savez_compressed(f, records=np.array(yearly))
    save(D / "closure.json", result)
    print(result)


if __name__ == "__main__":
    check()
