"""Training-only covariance EOF projection and explicitly intercept-free OLS."""

import numpy as np
from scipy.linalg import eigh, solve_triangular


def seasons(months):
    """DJF=0 in both hemispheres; months are numpy calendar-month dates."""
    return np.array([0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 0])[
        np.asarray(months).astype("datetime64[M]").astype(int) % 12
    ]


def anomalies(values, months, train):
    """Use only training samples for all twelve monthly climatologies."""
    labels = np.asarray(months).astype("datetime64[M]").astype(int) % 12
    train = np.asarray(train, int)
    climate = np.stack([values[train[labels[train] == m]].mean(0) for m in range(12)])
    if not np.isfinite(climate).all():
        raise ValueError("Incomplete training calendar or nonfinite target")
    return values - climate[labels], climate


def fold_basis(gram, months, train, modes=24):
    """Project every date onto training EOFs using a streamed spatial Gram.

    Gram may use ANY fixed monthly reference subtraction: the fold's C matrix
    cancels it exactly. Full-record means here are a computational reference,
    never learned fold preprocessing. No held-out row enters the training EVD.
    """
    train = np.asarray(train, int)
    labels = np.asarray(months).astype("datetime64[M]").astype(int) % 12
    c = np.eye(len(months))
    for m in range(12):
        rows = np.flatnonzero(labels == m)
        columns = train[labels[train] == m]
        if not len(columns):
            raise ValueError("Incomplete training calendar")
        c[np.ix_(rows, columns)] -= 1 / len(columns)
    centered = c @ gram @ c.T
    n = len(train)
    eigen, u = eigh(
        centered[np.ix_(train, train)] / (n - 1),
        subset_by_index=(n - modes, n - 1),
    )
    eigen, u = eigen[::-1], u[:, ::-1]
    if eigen[-1] <= np.trace(centered[np.ix_(train, train)]) / (n - 1) * 1e-12:
        raise ValueError("Requested EOFs exceed training numerical rank")
    pc = centered[:, train] @ u / (eigen * np.sqrt(n - 1))
    np.testing.assert_allclose(
        pc[train].T @ pc[train] / (n - 1), np.eye(modes), atol=2e-11
    )
    np.testing.assert_allclose(pc[train].mean(0), 0, atol=2e-11)
    return pc, eigen


def prescribed_prediction(pcs, months, coefficient):
    """Apply fixed annual/seasonal slopes to supplied PCs, without recentering.

    The caller owns the predictor realization. Neither fitting nor an ocean
    physical kernel is involved, so historical PCs can later be replaced by
    independently justified synthetic PCs through the same explicit interface.
    """
    pc, beta = np.asarray(pcs, float), np.asarray(coefficient, float)
    if (
        beta.ndim != 3
        or beta.shape[0] not in [1, 4]
        or pc.ndim != 2
        or pc.shape[1] != beta.shape[1]
        or len(pc) != len(months)
        or not np.isfinite(pc).all()
        or not np.isfinite(beta).all()
    ):
        raise ValueError("Require aligned finite PCs, dates and fixed slope maps")
    group = seasons(months) if len(beta) == 4 else np.zeros(len(pc), int)
    out = np.empty((len(pc), beta.shape[-1]))
    for s, b in enumerate(beta):
        use = group == s
        out[use] = pc[use] @ b
    return out


class InterceptFreeDesign:
    """Uncentred QR, with independent joint fits for each season and mode count."""

    def __init__(self, pc, months, train, count, seasonal):
        self.pc = np.asarray(pc[:, :count], float)
        self.months = months
        self.group = seasons(months) if seasonal else np.zeros(len(pc), int)
        self.factors = []
        self.diagnostics = []
        for group in range(4 if seasonal else 1):
            ids = np.asarray(train, int)
            ids = ids[self.group[ids] == group]
            x = self.pc[ids]
            singular = np.linalg.svd(x, compute_uv=False)
            rank = int(np.linalg.matrix_rank(x))
            if rank != count:
                raise ValueError(
                    "Rank-deficient seasonal predictors; no regularization"
                )
            q, r = np.linalg.qr(x, mode="reduced")
            self.factors.append((ids, q, r))
            self.diagnostics.append(
                {
                    "group": group,
                    "samples": len(ids),
                    "rank": rank,
                    "condition_number": float(singular[0] / singular[-1]),
                    "singular_values": singular.tolist(),
                    "predictor_means": x.mean(0).tolist(),
                }
            )

    def fit(self, target):
        """Target already uses training-only monthly anomalies; no recentering."""
        return np.stack(
            [solve_triangular(r, q.T @ target[ids]) for ids, q, r in self.factors]
        )

    def predict(self, coefficient):
        """Historical or future externally supplied PCs use the same slope maps."""
        return prescribed_prediction(self.pc, self.months, coefficient)
