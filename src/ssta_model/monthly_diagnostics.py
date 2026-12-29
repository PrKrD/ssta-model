"""Shared site-independent stage, solver, transport and regional diagnostics."""

import json
from pathlib import Path

import numpy as np

from ssta_model.core.preview import diffusion_stepper
from ssta_model.file_identity import digest as checksum
from ssta_model.physics.ekman_mean_gradient import RADIUS, spherical_gradient
from ssta_model.physics.masked_advection import MaskedMUSCL

RHO_CP = 1025.0 * 3990.0
REGIONS = {
    "North Atlantic": ("north", 20, 65, -80, 0),
    "North Pacific": ("north", 20, 65, 120, -100),
    "South Atlantic": ("south", -60, -20, -70, 20),
    "South Pacific": ("south", -60, -20, 150, -70),
    "Southern Indian Ocean": ("south", -60, -20, 20, 150),
}


REGION_NAMES = [
    "Global",
    "North",
    "South",
    "North Atlantic",
    "North Pacific",
    "South Atlantic",
    "Southern Indian Ocean",
]


def region_cells(lat, lon, name):
    if name == "Global":
        return np.ones(len(lat), bool)
    if name in ["North", "South"]:
        return lat > 0 if name == "North" else lat < 0
    _, south, north, west, east = REGIONS[name]
    lon = (lon + 180) % 360 - 180
    return (
        (lat >= south)
        & (lat <= north)
        & (
            (lon >= west) & (lon < east)
            if west < east
            else (lon >= west) | (lon < east)
        )
    )


BOXES = {
    "Gulf Stream": (30, 45, -80, -40),
    "Labrador Greenland": (50, 80, -65, -10),
    "Kuroshio": (25, 45, 125, 170),
    "Brazil Malvinas": (-55, -30, -65, -35),
    "ACC": (-65, -45, -180, 180),
    "Nordic Seas": (60, 80, -20, 40),
    "Arctic edge": (75, 90, -180, 180),
    "Antarctic edge": (-90, -65, -180, 180),
    "Mediterranean": (30, 46, -6, 37),
    "Black Sea": (40, 48, 27, 42),
}


def domains(lat, lon):
    yy, xx = np.meshgrid(lat, (lon + 180) % 360 - 180, indexing="ij")
    result = {
        name: region_cells(yy.ravel(), xx.ravel(), name).reshape(yy.shape)
        for name in REGION_NAMES
    }
    for name, (s, n, w, e) in BOXES.items():
        result[name] = (yy >= s) & (yy <= n) & (xx >= w) & (xx < e)
    return result


def quantiles(value, weight, probabilities=(0.01, 0.5, 0.99)):
    good = np.isfinite(value) & np.isfinite(weight) & (weight > 0)
    v, w = np.asarray(value)[good], np.asarray(weight)[good]
    if not len(v):
        return [None for _ in probabilities]
    order = np.argsort(v)
    return np.interp(probabilities, np.cumsum(w[order]) / w.sum(), v[order]).tolist()


def weighted_stats(field, area, use):
    use = use & np.isfinite(field) & (area > 0)
    if not use.any():
        return {"cells": 0}
    v, w = field[use], area[use]
    return {
        "cells": int(use.sum()),
        "area_m2": float(w.sum()),
        "mean": float(np.average(v, weights=w)),
        "rms": float(np.sqrt(np.average(v * v, weights=w))),
        "min": float(v.min()),
        "max": float(v.max()),
        "p01_p50_p99": quantiles(v, w),
    }


def write_json(path, value):
    """Never overwrite execution evidence, including failed or partial records."""
    with Path(path).open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def code_records(root):
    return {
        str(p.relative_to(root)): checksum(p)
        for p in (root / "src/ssta_model").rglob("*.py")
    }


def gradient_magnitude(field, data):
    """Use the existing S01/S04 strict stencil, excluding reduced polar caps."""

    ordinary = abs(data["latitude"]) != 90
    dx, dy = spherical_gradient(
        field[ordinary],
        data["latitude"][ordinary],
        data["longitude"],
        data["active"][ordinary],
    )
    result = np.full_like(field, np.nan)
    result[ordinary] = np.hypot(dx, dy)
    return result


def content(state, data):
    valid = data["active"]
    v = (data["area"] * data["H"])[valid]
    t = state[valid]
    if not np.isfinite(t).all():
        raise ValueError("Nonfinite active anomaly")
    positive = RHO_CP * float(np.sum(v * np.maximum(t, 0)))
    negative = RHO_CP * float(np.sum(v * np.minimum(t, 0)))
    weights = np.where(valid, data["area"] * data["H"], 0.0)
    spread = centroid(abs(state), weights, data["latitude"], data["longitude"])
    return {
        "signed_heat_J": positive + negative,
        "positive_heat_J": positive,
        "negative_heat_J": negative,
        "absolute_heat_J": positive - negative,
        "volume_weighted_mean_K": float(np.average(t, weights=v)),
        "volume_weighted_square_norm_K2_m3": float(np.sum(v * t * t)),
        "minimum_K": float(t.min()),
        "peak_K": float(t.max()),
        "absolute_centroid_latitude": spread["latitude"],
        "absolute_centroid_longitude": spread["longitude"],
        "absolute_spread_km": spread["spread_km"],
    }


class ProbeGrid(MaskedMUSCL):
    """Observe actual SSP-RK2 RHS quadrature, returning original kernel results."""

    def rhs(self, t, boundary, order=2):
        if self.kernel is None:
            # reconstructed_faces validates both the packed state and boundary.
            faces = self.reconstructed_faces(t, boundary, order)
            result = self._rhs_from_faces(t, faces)
        else:
            result = super().rhs(t, boundary, order)
            faces = self._q
        # Borrow synchronously: the native kernel overwrites _q at the next RHS.
        self._observe_faces(t, faces, result[1])
        return result

    def _observe_faces(self, t, faces, info):
        q = faces[self.open]
        up = np.maximum(self.divergence, 0) * t
        down = np.maximum(-self.divergence, 0) * t
        export = np.maximum(self.outward, 0) * q
        incoming = np.maximum(-self.outward, 0) * q
        self.samples.append(
            tuple(float(np.sum(v)) for v in (up, down, export, incoming))
        )
        return up, down, export, incoming

    def step(self, *args, **kwargs):
        self.samples = []
        result = super().step(*args, **kwargs)
        dt = result[1]["dt_seconds"]
        summed = 0.5 * dt * np.sum(self.samples, axis=0)
        self.last_quadrature = dict(
            zip(
                ["up_A_K_m3", "down_A_K_m3", "export_K_m3", "import_K_m3"],
                map(float, summed),
            )
        )
        np.testing.assert_allclose(
            self.last_quadrature["up_A_K_m3"] - self.last_quadrature["down_A_K_m3"],
            result[1]["divergence_correction_K_m3"],
            rtol=1e-12,
            atol=1e-9,
        )
        return result


def _contrast_support(item):
    """Fixed four-neighbour stencil and corresponding native area weights."""
    data = item["data"]
    active = data["active"]
    use = active.copy()
    for dy, dx in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        use &= np.roll(active, (dy, dx), (0, 1))
    use[[0, -1]] = False
    lat = data["latitude"]
    for i in range(1, len(lat) - 1):
        if not np.isclose(lat[i - 1] - lat[i], lat[i] - lat[i + 1]):
            use[i] = False
    return use, data["area"][use]


def roughness(state, item, *, support=None):
    """Four-neighbour temperature contrast, K; diagnostic, not the flux operator."""
    use, w = _contrast_support(item) if support is None else support
    values = state - 0.25 * (
        np.roll(state, 1, 0)
        + np.roll(state, -1, 0)
        + np.roll(state, 1, 1)
        + np.roll(state, -1, 1)
    )
    contrast = values[use]
    return float(np.sqrt(np.average(contrast**2, weights=w))), float(
        abs(contrast).max()
    )


def high_mode(s):
    """Same deterministic sparse power diagnostic as N02; not an exact eigenmode."""
    from scipy.sparse import diags

    g = s.geometry
    relaxation = g.area * s.gamma / s.rho_cp
    if s.additional_rate is not None:
        relaxation = relaxation + s.additional_mass_rate
    inv = 1 / np.sqrt(g.mass)
    operator = diags(inv) @ (g.matrix + diags(relaxation)) @ diags(inv)
    v = np.random.default_rng(0).normal(size=len(inv))
    v /= np.linalg.norm(v)
    for _ in range(40):
        v = operator @ v
        v /= np.linalg.norm(v)
    mode = inv * v
    return mode / abs(mode).max()


class GradientStencil:
    """Strict wet centres in row-major order, without dry or cap temporaries."""

    def __init__(self, data):
        # Reuse the authoritative stencil and its coordinate checks once.
        support = np.isfinite(
            gradient_magnitude(np.zeros_like(data["area"], dtype=float), data)
        )
        lat = np.deg2rad(data["latitude"][abs(data["latitude"]) != 90])
        lon = np.deg2rad(data["longitude"])
        self.weights = data["area"][support]
        self.dy = 2 * RADIUS * (lat[1] - lat[0])
        y, x = np.nonzero(support)
        width = support.shape[1]
        self.dx = (
            2 * RADIUS * (lon[1] - lon[0]) * np.cos(np.deg2rad(data["latitude"]))[y]
        )
        self.left = y * width + (x - 1) % width
        self.right = y * width + (x + 1) % width
        self.up = (y - 1) * width + x
        self.down = (y + 1) * width + x

    def rms(self, state):
        t = state.ravel()
        east = (t[self.right] - t[self.left]) / self.dx
        north = (t[self.down] - t[self.up]) / self.dy
        return float(
            np.sqrt(np.average(np.hypot(east, north) ** 2, weights=self.weights)) * 1e5
        )


class StageMonitor:
    """Read-only N02/N03 scalar diagnostics after each actual A/B split stage."""

    def __init__(self, item, s):
        self.item = item
        self.s = s
        self.gradient = None
        self.contrast_support = _contrast_support(item)
        self.mode = high_mode(s)
        self.normal = float(np.sum(s.geometry.mass * self.mode**2))
        self.records = []
        self.month = None
        self.seconds = {"A": 0.0, "B": 0.0, "initial": 0.0}

    def sample(self, state, kind, dt, *, detail=True):
        from time import perf_counter

        started = perf_counter()
        s = self.s
        data = self.item["data"]
        g = s.geometry
        reduced = g.reduce(state, s.native_mass) / g.mass
        active = state[data["active"]]
        r = m = gradient = projection = None
        if detail:
            if self.gradient is None:
                self.gradient = GradientStencil(data)
            gradient = self.gradient.rms(state)
            r, m = roughness(state, self.item, support=self.contrast_support)
            projection = float(np.sum(g.mass * reduced * self.mode) / self.normal)
        self.records.append(
            {
                "month": self.month,
                "stage_index": len(self.records),
                "operator": kind,
                "dt_seconds": float(dt),
                "high_mode_projection_K": projection,
                "volume_weighted_square_norm_K2_m3": float(np.sum(g.mass * reduced**2)),
                "neighbour_contrast_rms_K": r,
                "neighbour_contrast_maximum_K": m,
                "gradient_rms_K_100km": gradient,
                "minimum_K": float(active.min()),
                "maximum_K": float(active.max()),
            }
        )
        self.seconds[kind] += perf_counter() - started

    def proxy(self, actual, kind):
        monitor = self

        class Proxy:
            def __getattr__(self, name):
                return getattr(actual, name)

            def step(self, *args, **kwargs):
                result = actual.step(*args, **kwargs)
                monitor.sample(result[0], kind, args[2] if kind == "B" else args[1])
                return result

        return Proxy()


class SolverSink:
    """Small scalar record per implicit solve, including the rejected solve."""

    def __init__(self, item, label):
        self.item = item
        self.label = label
        self.records = []
        self.month = None
        self.month_step = 0

    percentile_stride = 1

    @property
    def report_percentiles(self):
        return (self.month_step + 1) % self.percentile_stride == 0

    def begin_month(self, month):
        self.month = str(month)
        self.month_step = 0

    def __call__(self, record):
        self.month_step += 1
        y, x = np.unravel_index(
            record["representative_native_index"], self.item["grid"].shape
        )
        self.records.append(
            {
                **record,
                "experiment": self.label,
                "month": self.month,
                "coupling_step": self.month_step,
                "latitude": float(self.item["data"]["latitude"][y]),
                "longitude": float(self.item["data"]["longitude"][x]),
            }
        )


def stepper(item, parameters, rtol, sink, *, control=False):
    rate = (
        None
        if control
        else np.where(item["exchange"]["supported"], item["exchange"]["lambda"], 0.0)
    )
    s = diffusion_stepper(
        item["geometry"],
        item["data"],
        parameters["gamma_w_m2_k"],
        parameters["kappa_m2_s"],
        rate,
    )
    # Explicit opt-in N01 settings. The shared factory/API defaults are untouched.
    s.geometry.kernel = item["grid"].kernel if "grid" in item else None
    if s.geometry.kernel is not None:
        # Wet-pairs-v2 may supply strided columns. Pack once on the owned copy.
        s.geometry.left = np.ascontiguousarray(s.geometry.left)
        s.geometry.right = np.ascontiguousarray(s.geometry.right)
    s.rtol = rtol
    s.diagnostics = sink
    return s


RADIUS_KM = 6371.0


def xyz(latitude, longitude):
    latitude, longitude = np.broadcast_arrays(
        np.deg2rad(latitude), np.deg2rad(longitude)
    )
    return np.stack(
        [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude),
        ],
        axis=-1,
    )


def centroid(field, weights, latitude, longitude):
    """Positive-anomaly weighted spherical-vector mean; never average wrapped longitude."""
    vectors = xyz(latitude[:, None], longitude[None, :])
    weight = np.where(
        np.isfinite(field) & np.isfinite(weights), np.maximum(field, 0) * weights, 0
    )
    total = float(weight.sum())
    if total <= 0:
        return {
            "latitude": None,
            "longitude": None,
            "spread_km": None,
            "resultant_fraction": 0.0,
            "positive_weight": total,
        }
    vector = np.sum(vectors * weight[..., None], axis=(0, 1)) / total
    fraction = float(np.linalg.norm(vector))
    if fraction < 1e-6:
        return {
            "latitude": None,
            "longitude": None,
            "spread_km": None,
            "resultant_fraction": fraction,
            "positive_weight": total,
        }
    direction = vector / fraction
    distance = (
        2
        * RADIUS_KM
        * np.arcsin(np.clip(np.linalg.norm(vectors - direction, axis=-1) / 2, 0, 1))
    )
    return {
        "latitude": float(
            np.rad2deg(np.arctan2(direction[2], np.hypot(*direction[:2])))
        ),
        "longitude": float(np.rad2deg(np.arctan2(direction[1], direction[0]))),
        "spread_km": float(np.sqrt(np.sum(weight * distance**2) / total)),
        "resultant_fraction": fraction,
        "positive_weight": total,
    }
