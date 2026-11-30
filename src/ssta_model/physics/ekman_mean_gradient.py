"""Anomalous depth-integrated Ekman transport across a fixed temperature proxy.

Scalar gradients are K/m, transports m²/s, and effective heating W/m².
This is horizontal transport heating, not an air–sea turbulent heat flux.
"""

import numpy as np

RADIUS = 6_371_000.0


def spherical_gradient(temperature, latitude, longitude, ocean):
    """Centred spherical scalar derivative, cyclic east; strict wet stencils.

    Both latitude orientations work. No one-sided coast/domain-edge estimates,
    pole extrapolation, missing-data fill or differentiation across land.
    """
    t = np.asarray(temperature, dtype=float)
    lat, lon = np.asarray(latitude, float), np.asarray(longitude, float)
    wet = np.asarray(ocean, bool)
    if t.shape != (len(lat), len(lon)) or wet.shape != t.shape:
        raise ValueError("Temperature, coordinates and ocean shapes differ")
    if min(len(lat), len(lon)) < 3:
        raise ValueError("At least three centres per direction required")
    for c in [lat, lon]:
        d = np.diff(c)
        if not np.isfinite(c).all() or d[0] == 0 or not np.allclose(d, d[0]):
            raise ValueError("Uniform finite monotonic coordinates required")
    if lon[1] <= lon[0] or not np.isclose(lon[-1] - lon[0] + lon[1] - lon[0], 360):
        raise ValueError("Unique cyclic increasing longitude required")
    if np.any(abs(lat) > 90):
        raise ValueError("Latitude outside poles")
    valid = wet & np.isfinite(t)
    support = valid & np.roll(valid, 1, 1) & np.roll(valid, -1, 1)
    support[1:-1] &= valid[:-2] & valid[2:]
    support[[0, -1]] = False
    support &= abs(lat[:, None]) < 90
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    east, north = np.full_like(t, np.nan), np.full_like(t, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        dx = (np.roll(t, -1, 1) - np.roll(t, 1, 1)) / (
            2 * RADIUS * (lam[1] - lam[0]) * np.cos(phi[:, None])
        )
        dy = np.full_like(t, np.nan)
        dy[1:-1] = (t[2:] - t[:-2]) / (2 * RADIUS * (phi[1] - phi[0]))
    east[support], north[support] = dx[support], dy[support]
    return east, north


def transport_heating(mx, my, gradient_east, gradient_north, *, rho=1025.0, cp=3990.0):
    """Q'_Ek=-rho_o c_o V'_Ek dot grad_h(Theta_bar); positive warms.

    V'_Ek is anomalous depth-integrated transport (m²/s); Q'_Ek is W/m².
    The unchanged mx/my and rho/cp arguments map to the notes' V'_Ek and rho_o/c_o.

    No mean transport, intercept, H division or vertical exchange is included.
    Unsupported inputs propagate as missing, including zero times missing.
    """
    mx, my, gx, gy = np.broadcast_arrays(mx, my, gradient_east, gradient_north)
    support = np.isfinite(mx) & np.isfinite(my) & np.isfinite(gx) & np.isfinite(gy)
    return np.where(support, -rho * cp * (mx * gx + my * gy), np.nan)
