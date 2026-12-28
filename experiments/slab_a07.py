"""Cross-check analytical slab against independent matrix propagation."""

import numpy as np
from a07 import D, check
from analyse_a04b import table
from scipy.linalg import expm, solve_continuous_lyapunov

from ssta_model.analysis.feedback_identification import CP, GAMMA, slab, transfer


def integrate(h, tau, d, k):
    b = 86400 / (CP * h)
    a = np.array([[-b * GAMMA, b], [0, -1 / tau]])
    v = solve_continuous_lyapunov(a, -np.diag([0, 2 / tau]))
    m = expm(d * a)
    avg = np.linalg.solve(d * a, m - np.eye(2))
    ans = {}
    for n, key in enumerate(["instant", "endpoint", "box"]):
        cov = (
            np.linalg.matrix_power(m, k - int(n > 0))
            @ np.linalg.matrix_power(avg, n)
            @ v
        )
        ans[key] = GAMMA - cov[1, 0] / cov[0, 0]
    var = 2 * np.linalg.solve(d * a, avg - np.eye(2)) @ v
    ans["r_box"] = (avg @ avg @ v)[1, 1] / var[1, 1]
    return ans


def recurrence(h, freq):
    u = GAMMA * 86400 * 365.25 / (12 * CP * h)
    x = 0j
    for j in range(5000):
        q = np.exp(2j * np.pi * freq * j / 12)
        old = x
        x = old * np.exp(-u) + q * (-np.expm1(-u)) / GAMMA
    return np.array([x, (q - (x - old) * GAMMA / u) / GAMMA]) / q


def main():
    ou, thermal = [], []
    for h in [50, 100, 150, 300]:
        for tau in [5, 10, 20]:
            for d in [28, 29, 30, 31]:
                for k in [1, 2, 3]:
                    z = slab(h, tau, d, k)
                    for key, v in integrate(h, tau, d, k).items():
                        check(z[key], v, rtol=1e-9, atol=1e-10)
                    ou.append(dict(H=h, tau=tau, width=d, k=k, **z))
        for freq in [1 / 7, 1, 3, 6]:
            t = transfer(h, freq)
            check(t[1:], recurrence(h, freq), rtol=1e-9, atol=1e-10)
            thermal.append(
                dict(
                    H=h,
                    frequency=freq,
                    continuous=abs(t[0]) ** 2,
                    end=abs(t[1] / t[0]) ** 2,
                    mean=abs(t[2] / t[0]) ** 2,
                )
            )
    table(D / "slab_verified.csv", ou)
    table(D / "thermal_verified.csv", thermal)


if __name__ == "__main__":
    main()
