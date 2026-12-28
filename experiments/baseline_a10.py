"""Reproduce the sealed comparison without regenerating any Q data."""

import numpy as np
import xarray as xr
from a10 import B, D, Q, em, read, save

from ssta_model.analysis import (
    ecco_comparison as ec,
)
from ssta_model.analysis import (
    ecco_reconstruction as er,
)
from ssta_model.analysis import (
    ecco_statistics as es,
)


def inputs():
    return xr.load_dataset(B / "native.nc", decode_timedelta=False), xr.load_dataset(
        Q / "matched.nc"
    )


def run():
    native, m = inputs()
    np.testing.assert_array_equal(native.seconds, ec.DT)
    ref = read(B / "statistics.json")["cuts"]
    for k, data in em.operators(native).data_vars.items():
        np.testing.assert_array_equal(data, m[k])
    assert m.sizes["cell"] == 120 and m.complete.values.sum() == 90
    for i, cut in enumerate(er.CUTS):
        n = native.isel(cut=i)
        a = n.area.values
        er.gates(n, a)
        v = (a / a.sum()) * n.reference_h.values
        z, _ = es.ledger(n, ec.ALL)
        x, j = z.T_prime.values, z.T_J.values
        rx, rj, rw = es.regional(x, j, v / v.sum())
        for label, y, t, w in [("local", x, j, a / a.sum()), ("regional", rx, rj, rw)]:
            actual = es.serial(es.details(y, t, ec.DT, ec.ALL, w))
            assert actual == ref[cut]["primary"][label]
        for key, name, op in [
            ("T", "ECCO", m.ecco_map.values[i]),
            ("C", "ECCO_C", m.ecco_area.values),
        ]:
            np.testing.assert_allclose(
                n[key].values @ op.T, m[name].values[i], rtol=2e-15, atol=0
            )
            np.testing.assert_array_equal(
                np.einsum("cn,tnp->tcp", op, es.raw(n)[key]), m[name + "_I"].values[i]
            )
        print(cut, "native and remap passed")
    old = read(Q / "process.json")
    states = read(Q / "states.json")
    for key, d, whole in ec.views(m):
        assert es.serial(ec.states(d, whole)) == {
            k: v for k, v in states[key].items() if k != "support"
        }
        assert es.serial(ec.compare_process(d)) == old[key], key
    base = m.isel(cut=0)
    for k in range(5):
        assert es.serial(ec.compare_process(base, omit=k)) == old["omit" + str(k)]
    assert es.serial(ec.compare_process(base, equal=True)) == old["equal"]
    print("Q3 processes passed")
    for name, d in [
        ("blocks", base),
        ("whole_blocks", base.isel(cell=np.flatnonzero(m.complete.values))),
    ]:
        assert es.serial(ec.draws(d)) == read(Q / (name + ".json"))
        print(name, "passed")
    save(
        D / "baseline.json",
        dict(
            cuts=er.CUTS,
            matched=120,
            complete=90,
            process=list(old),
            blocks=[3125, 125],
        ),
    )


if __name__ == "__main__":
    run()
