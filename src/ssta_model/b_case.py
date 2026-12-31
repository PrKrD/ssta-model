"""Bounded prospective V04-B case admission, not a historical replay launcher."""

import hashlib
import json
import tomllib
from dataclasses import dataclass

import numpy as np

from ssta_model.file_identity import bounded_path
from ssta_model.file_identity import digest as checksum
from ssta_model.physics.masked_advection import OPERATOR

CONFIG = "configs/v04b_prescribed_subsurface.toml"
CONFIG_SHA = "67bd5a1b575efa4d725d48416b0247ac0ec59248fc3d91388d9563c0f52fa6ad"
MONTHS = np.datetime64("2008-01", "M") + np.arange(61)


def frozen_config(root):
    path = bounded_path(root, CONFIG)
    if checksum(path) != CONFIG_SHA:
        raise ValueError("Frozen V04-B configuration changed")
    return tomllib.loads(path.read_text())


@dataclass(frozen=True)
class Case:
    phase: str
    hemisphere: str
    days: float
    gamma: float
    kappa: float
    cg_rtol: float
    cfl: float
    method: str
    splitting: str
    backend: str
    operator: str = OPERATOR
    configuration_sha256: str = CONFIG_SHA
    precision: str = "float64"
    initial: str = "exact zero at 2008-02-01"
    clock: str = "60 completed monthly endpoints; 2008-02 through 2013-01"
    forcing: str = "Annual24; original scores; no intercept"
    circulation: str = "cnes_cls22_supplied/e3_complete_known_faces"

    def parameters(self):
        return {"gamma_w_m2_k": self.gamma, "kappa_m2_s": self.kappa}


def resolve(root, phase, h, days, backend):
    return resolve_settings(frozen_config(root), phase, h, days, backend)


def resolve_settings(cfg, phase, h, days, backend):
    p, n = cfg["physics"], cfg["numerics"]
    if (
        phase not in ("control", "B0", "B1")
        or h not in ("north", "south")
        or days not in (n["coupling_days"], n["reference_days"])
        or backend not in ("numpy", "native")
    ):
        raise ValueError("Invalid B case, hemisphere, timestep or backend")
    return Case(
        phase,
        h,
        days,
        p["gamma"],
        p["kappa"],
        n["cg_rtol"],
        n["cfl"],
        n["implicit_method"],
        n["splitting"],
        backend,
    )


def dated(case, months):
    """Keep the original physics; describe the actual zero-start experiment."""
    from dataclasses import replace

    return replace(
        case,
        initial=f"exact zero at {months[1]}-01",
        clock=f"{len(months) - 1} completed monthly endpoints; {months[1]} through {months[-1]}",
    )


def fingerprint(array):
    a = np.ascontiguousarray(array)
    h = hashlib.sha256(str((a.shape, a.dtype.str)).encode())
    h.update(a.view(np.uint8))
    return h.hexdigest()


def input_manifest(item, forcing, h):
    """Fingerprint prepared fields, not display geometry or a disabled donor."""
    d = item["data"]
    g = item["geometry"]
    return dict(
        hemisphere=h,
        fields={
            k: fingerprint(d[k])
            for k in (
                "latitude",
                "longitude",
                "active",
                "core",
                "H",
                "area",
                "east",
                "south",
            )
        },
        matrices={
            k: [fingerprint(a) for a in (m.data, m.indices, m.indptr)]
            for k, m in (("matrix", g.matrix.tocsr()), ("line", g.line_matrix.tocsr()))
        },
        diffusion={
            k: fingerprint(getattr(g, k))
            for k in (
                "active",
                "mapping",
                "area",
                "mass",
                "left",
                "right",
                "conductance",
            )
        },
        operator=item["grid"].operator_identity(),
        circulation=item["circulation_selection"],
        annual24={
            k: fingerprint(getattr(forcing, k)) for k in ("pcs", "turbulent", "ekman")
        },
        forcing_identity=forcing.identity,
    )


def qualify_pair(root, item, forcing, h, expected_sha256):
    """Build the actual pair's solvers and records, without advancing or publishing."""
    from ssta_model.data.annual24 import AnnualForcing
    from ssta_model.monthly import MonthlyRunner
    from ssta_model.physics.paired_exchange import paired_exchange

    manifest = input_manifest(item, forcing, h)
    digest = hashlib.sha256(
        json.dumps(manifest, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    if digest != expected_sha256:
        raise ValueError("Prepared B input manifest mismatch")
    d = item["data"]
    valid = d["active"]
    g = item["geometry"]
    if (
        valid.dtype != bool
        or d["core"].dtype != bool
        or np.any(d["core"] & ~valid)
        or not np.array_equal(g.active, np.flatnonzero(valid))
    ):
        raise ValueError("B active mask mismatch")
    for k in ("area", "H"):
        if not np.all(np.isfinite(d[k][valid]) & (d[k][valid] > 0)):
            raise ValueError("Invalid B area or depth")
    if (
        type(forcing) is not AnnualForcing
        or forcing.pcs.shape != (61, 24)
        or forcing.turbulent.shape != (24, *valid.shape)
        or forcing.ekman.shape != forcing.turbulent.shape
        or not np.isfinite(forcing.pcs).all()
        or any(
            not np.isfinite(v[:, valid]).all()
            for v in (forcing.turbulent, forcing.ekman)
        )
    ):
        raise ValueError("Invalid prepared Annual24 support")
    if not np.array_equal(
        g.mass, g.reduce(d["H"], d["area"][valid])
    ) or not np.array_equal(g.area, g.reduce(np.ones(valid.shape), d["area"][valid])):
        raise ValueError("B physical volume or area mismatch")
    exchange = paired_exchange(item["grid"], d["area"], d["H"])
    if any(
        not np.array_equal(item["exchange"][k], exchange[k], equal_nan=True)
        for k in ("supported", "lambda", "divergence_m3_s")
    ):
        raise ValueError("B exchange graph mismatch")
    records = {}
    for phase in ("control", "B0"):
        case = resolve(root, phase, h, 0.5, "numpy")
        runner = MonthlyRunner(
            root,
            {},
            item,
            h,
            control=phase == "control",
            days=case.days,
            configuration_path=CONFIG,
            forcing_provider=forcing,
            months=MONTHS,
            b_case=case,
            preflight_only=True,
        )
        records[phase] = runner.effective_case()
    return dict(input_sha256=digest, inputs=manifest, cases=records)
