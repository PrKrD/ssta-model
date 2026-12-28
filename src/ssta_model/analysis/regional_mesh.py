"""A04c regional geometry. No native velocities or native layer depths."""

from types import SimpleNamespace

import numpy as np

from ssta_model.physics.masked_advection import MaskedMUSCL

MC = MaskedMUSCL.monotonized_central
R = 6371000.0
L = R * np.deg2rad(0.25)
# NW NE SW SE; internal east (two rows), south (two columns).
LEFT = np.array([0, 2, 0, 1])
RIGHT = np.array([1, 3, 2, 3])
INC = np.eye(4)[:, LEFT] - np.eye(4)[:, RIGHT]


def distance(lat, lon):
    y = np.deg2rad(lat[:, None])
    x = np.deg2rad(np.maximum(abs((lon[None, :] + 37.5 + 180) % 360 - 180) - 7.5, 0))
    t = np.clip(np.arctan2(np.sin(y), np.cos(y) * np.cos(x)), *np.deg2rad([48, 56]))
    return (
        R
        / 1000
        * np.arccos(
            np.clip(np.sin(y) * np.sin(t) + np.cos(y) * np.cos(t) * np.cos(x), -1, 1)
        )
    )


def verify(a, b, scale=1):
    err = abs(np.asarray(a) - b) / np.maximum(1, abs(np.asarray(scale)))
    if not np.all(err <= 1e-10):
        raise ValueError(("Conservation", np.max(err)))
    return float(np.max(err, initial=0))


def project(wet, b, target):
    """B x=b. Orthogonal correction in volume flux units, by wet pattern."""
    out = np.zeros_like(target, dtype=float)
    ranks = np.zeros(len(wet), int)
    for pattern in np.unique(wet, axis=0):
        rows = (wet == pattern).all(1)
        use = pattern[LEFT] & pattern[RIGHT]
        mat = INC[:, use]
        if use.any():
            ranks[rows] = np.linalg.matrix_rank(mat)
            z = target[rows][:, use]
            out[np.ix_(rows, use)] = z + (b[rows] - z @ mat.T) @ np.linalg.pinv(mat).T
    verify(out @ INC.T, b, np.sum(abs(b) + abs(target), axis=1)[:, None])
    return out, ranks


def split_flux(flux, length):
    total = length.sum(1)
    if np.any((total == 0) & (flux != 0)):
        raise ValueError("Unsupported flux")
    f = flux[:, None] * length / np.where(total > 0, total, 1)[:, None]
    verify(f.sum(1), flux, flux)
    return f


def children(ids):
    i, j = divmod(ids, 720)
    assert np.all((i > 1) & (i < 139) & (j > 2) & (j < 717))
    return ((2 * i - 1) * 1440 + 2 * j)[:, None] + [0, 1, 1440, 1441]


def parent(ids):
    i, j = divmod(ids, 1440)
    return (i + 1) // 2 * 720 + j // 2


def internal(ids, c, n, flux, shear):
    kids = children(ids)
    wet = n.active[kids]
    a = n.area[kids] * wet
    west, east, north, south = (
        flux[k][idx]
        for k, idx in [
            (0, kids[:, [0, 2]] - 1),
            (0, kids[:, [1, 3]]),
            (1, kids[:, [0, 1]] - 1440),
            (1, kids[:, [2, 3]]),
        ]
    )
    external = np.c_[
        -west[:, 0] - north[:, 0],
        east[:, 0] - north[:, 1],
        -west[:, 1] + south[:, 0],
        east[:, 1] + south[:, 1],
    ]
    gross = np.sum(abs(west) + abs(east) + abs(north) + abs(south), 1)
    verify(external.sum(1), c.div[ids], gross)
    target = np.c_[(west + east) / 2, (north + south) / 2]
    if shear:
        for k, (step, across) in enumerate([(1, 720), (720, 1)]):
            eligible = np.logical_and.reduce(
                [
                    c.core[q] & n.active[children(q)].all(1)
                    for q in (ids - across, ids, ids + across)
                ]
            )

            def mean(q, step=step, k=k):
                return (c.flux[k][q] + c.flux[k][q - step]) / 2

            m = mean(ids)
            s = np.where(
                eligible, MC(m - mean(ids - across), mean(ids + across) - m), 0
            )
            target[:, 2 * k : 2 * k + 2] += s[:, None] * np.array([-1, 1]) / 8
    desired = c.div[ids, None] * a / a.sum(1)[:, None]
    f, rank = project(wet, desired - external, target)
    actual = external + f @ INC.T
    err = verify(actual, desired, gross[:, None])
    for sign in (-1, 1):
        verify(
            np.maximum(sign * actual, 0).sum(1), np.maximum(sign * c.div[ids], 0), gross
        )
    flux[0][kids[:, [0, 2]]] = f[:, :2]
    flux[1][kids[:, [0, 1]]] = f[:, 2:]
    return dict(
        internal=f,
        rank=rank,
        wet=wet,
        div_error=err,
        cycle=f @ np.array([1, -1, -1, 1]) / 4,
    )


def mesh(c, n, halo, method):
    fine = method in ("linear", "shear")
    inside = (distance(c.lat, c.lon).ravel() <= halo) & c.active
    ids = np.flatnonzero(inside)
    ci = ids[c.core[ids]]
    kids = children(ids)
    a = n.area[kids] * n.active[kids]
    verify(a.sum(1), c.area[ids], c.area[ids])
    verify(a.sum(1) * c.h[ids], c.volume[ids], c.volume[ids])
    nodes = kids[n.active[kids]] if fine else ids
    par = parent(nodes) if fine else nodes
    area = n.area[nodes] if fine else c.area[ids]
    vol = area * c.h[par]
    width = 1440 if fine else 720
    size = len(n.active) if fine else len(c.active)
    active = n.active if fine else c.active
    core = (c.core[n.mapping] & n.active) if fine else c.core
    owners = n.mapping if fine else np.arange(size)
    # Include crossing edges once; only internal child edges need a new metric.
    flux = np.zeros((2, size)) if fine else c.flux
    conduct = np.zeros((2, size))
    lengths = np.zeros((2, size))
    for k, step in enumerate((1, 720)):
        q = np.union1d(ids, ids - step)
        kids = children(q)
        left = kids[:, [1, 3] if k == 0 else [2, 3]]
        right = left + (1 if k == 0 else 1440)
        length = (
            np.full(left.shape, L)
            if k == 0
            else L * np.cos(np.deg2rad(n.lat[left // 1440] - 0.125))
        )
        pair = n.active[left] & n.active[right]
        touch = c.core[q] | c.core[q + step]
        wet = n.ocean[left] & n.ocean[right]
        aperture = length * wet
        verify(aperture[touch].sum(1), c.length[k, q[touch]], L)
        if fine:
            f = split_flux(c.flux[k, q[touch]], aperture[touch])
            if np.any((f != 0) & ~pair[touch]):
                raise ValueError("Missing thermal neighbour")
            flux[k, left[touch]] = f
            lengths[k, left] = aperture
            metric = length / (
                L * np.cos(np.deg2rad(n.lat[left // 1440])) if k == 0 else L
            )
            conduct[k, left] = split_flux(2 * c.g[k, q], metric * pair)
            inn = kids[:, LEFT[2 * k : 2 * k + 2]]
            other = inn + (1 if k == 0 else 1440)
            ok = n.active[inn] & n.active[other]
            lengths[k, inn] = (
                L if k == 0 else L * np.cos(np.deg2rad(n.lat[inn // 1440] - 0.125))
            ) * ok
            dist = L * np.cos(np.deg2rad(n.lat[inn // 1440])) if k == 0 else L
            conduct[k, inn] = np.where(
                ok, 1000 * c.h[q, None] * lengths[k, inn] / dist, 0
            )
        else:
            lengths[k, q] = aperture.sum(1)
            conduct[k, q] = c.g[k, q]
    info = internal(ci, c, n, flux, method == "shear") if fine else {}
    index = np.full(size, -1, int)
    index[nodes] = np.arange(len(nodes))

    def faces(values, adv):
        rows = []
        for k, step in enumerate((1, width)):
            cells = nodes[core[nodes]] if adv else nodes
            j = np.union1d(cells, cells - step)
            j = j[values[k, j] != 0]
            assert np.isfinite(values[k, j]).all()
            rows.append((j, j + step, np.full_like(j, k)))
        left, r, k = map(np.concatenate, zip(*rows, strict=True))
        assert np.all(active[left] & active[r])
        i, j = index[left], index[r]
        if adv:
            i = np.where(core[left], i, -1)
            j = np.where(core[r], j, -1)
        both = (i >= 0) & (j >= 0)
        assert np.all((i >= 0) | (j >= 0))
        real = ~(core[left] & core[r]) if adv else np.zeros(len(left), bool)
        return SimpleNamespace(
            left=left,
            r=r,
            k=k,
            i=i,
            j=j,
            both=both,
            real=real,
            cut=~both & ~real,
            f=values[k, left],
            external=owners[np.where(i < 0, left, r)],
            cell=np.maximum(i, j),
            sign=np.where(i >= 0, 1, -1),
        )

    g = faces(conduct, False)
    e = faces(flux, True)
    donor = np.where(e.f > 0, e.left, e.r)
    stride = np.where(e.k == 0, 1, width)
    lo, hi = donor - stride, donor + stride
    eligible = core[donor] & core[lo] & core[hi]
    if method != "legacy" and not fine:
        eligible &= c.wet[e.k, lo] & c.wet[e.k, donor]
    e.eligible = eligible
    e.stencil = np.array(
        [donor, np.where(eligible, lo, donor), np.where(eligible, hi, donor)]
    )
    e.ghost = owners[e.stencil]
    e.local = index[e.stencil]
    e.pair = owners[np.array([e.left, e.r])[:, e.real]]
    e.length = lengths[e.k, e.left]
    assert np.all(e.length > 0)
    e.speed = abs(e.f) / e.length / c.h[owners[donor]]
    e.distance = (
        np.where(
            e.k == 0, np.cos(np.deg2rad((n if fine else c).lat[e.left // width])), 1
        )
        * L
        * (1 if fine else 2)
    )

    def scatter(x, y):
        return (
            np.bincount(e.i + 1, x, minlength=len(vol) + 1)[1:]
            + np.bincount(e.j + 1, y, minlength=len(vol) + 1)[1:]
        )

    div = scatter(e.f, -e.f)
    gross = scatter(abs(e.f), abs(e.f))
    verify(div, np.where(c.core[par], c.div[par] * vol / c.volume[par], 0), gross)
    return SimpleNamespace(
        ids=ids,
        ci=ci,
        nodes=nodes,
        par=par,
        area=area,
        v=vol,
        div=div,
        rate=gross / vol,
        e=e,
        g=g,
        scatter=scatter,
        info=info,
        group=np.searchsorted(ids, par),
        pv=c.volume[ids],
    )
