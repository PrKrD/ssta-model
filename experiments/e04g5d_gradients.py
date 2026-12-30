"""Equal-cell sensitivity and frontal concentration at monthly B0 endpoints."""

import numpy as np
from e04g5d import HEMS, MONTHS, D, endpoint, save
from e04g5d_compare import folder, grid


def jump(x):
    """Largest absolute valid four-neighbour difference; only longitude wraps."""
    dy = np.abs(np.diff(x, axis=0))
    dx = np.abs(x - np.roll(x, 1, axis=1))
    return np.fmax(
        np.fmax(dx, np.roll(dx, -1, axis=1)),
        np.fmax(
            np.pad(dy, ((1, 0), (0, 0)), constant_values=np.nan),
            np.pad(dy, ((0, 1), (0, 0)), constant_values=np.nan),
        ),
    )


def main():
    out = {}
    for h in HEMS:
        g, _ = grid(h)
        for i, m in enumerate(MONTHS[1:], 1):
            prefix = "a" if i <= 12 else "l"
            x = endpoint(folder(prefix + "R", h, m) / "states.nc")
            grad = jump(x)
            steep = grad >= np.nanquantile(grad, 0.9)
            for k in ("D25", "D50", "D24"):
                d = endpoint(folder(prefix + k, h, m) / "states.nc") - x
                squared = g["area"] * d**2
                peak = np.unravel_index(np.nanargmax(abs(d)), d.shape)
                out.setdefault(k, []).append(
                    dict(
                        hemisphere=h,
                        month=str(m),
                        squares=np.nansum(d * d),
                        n=int(g["active"].sum()),
                        steep=np.nansum(squared[steep]),
                        total=np.nansum(squared),
                        jump_K=grad[peak] if np.isfinite(grad[peak]) else None,
                        p90_K=np.nanquantile(grad, 0.9),
                    )
                )
    save(D / "gradients.json", out)


if __name__ == "__main__":
    main()
