"""Convergence criteria of means of SPD matrices, see docs/design.md."""

import numpy as np
from pyriemann.geometry.base import invsqrtm, logm, powm, sqrtm
from pyriemann.geometry.distance import distance_functions, distance_riemann

# means minimizing the mean squared distance of their metric
COST_METRICS = ("riemann", "logdet", "wasserstein", "thompson")


def _norm(A):
    return float(np.linalg.norm(A, ord="fro"))


def fixed_point_residual(mean, X, M, p=None):
    """Residual of the fixed-point equation of a mean, in whitened coordinates.

    Parameters
    ----------
    mean : str
        Name of the mean, key of ``pyriemann.geometry.mean.mean_functions``.
    X : ndarray, shape (n_matrices, n, n)
        SPD matrices.
    M : ndarray, shape (n, n)
        Current estimate of the mean.
    p : float | None
        Exponent of the power mean.

    Returns
    -------
    residual : float
        Frobenius norm of the residual, invariant to ``X -> c X, M -> c M``.
        NaN for means without a fixed-point equation.
    """
    eye = np.eye(M.shape[-1])
    M12, Mm12 = sqrtm(M), invsqrtm(M)
    Y = Mm12 @ X @ Mm12
    if mean == "riemann":
        R = logm(Y).mean(axis=0)
    elif mean == "logdet":
        R = 2 * np.linalg.inv(eye + Y).mean(axis=0) - eye
    elif mean == "power":
        R = powm(Y, p).mean(axis=0) - eye
    elif mean == "wasserstein":
        # mean of the optimal transport maps from M to X_i
        R = (Mm12 @ sqrtm(M12 @ X @ M12) @ Mm12).mean(axis=0) - eye
    else:
        return np.nan
    return _norm(R)


def criteria(mean, X, M, M_prev, M_ref, p=None):
    """Candidate stopping criteria and true error of an iterate.

    Parameters
    ----------
    mean : str
        Name of the mean, key of ``pyriemann.geometry.mean.mean_functions``.
    X : ndarray, shape (n_matrices, n, n)
        SPD matrices.
    M : ndarray, shape (n, n)
        Iterate ``M_k``.
    M_prev : ndarray, shape (n, n) | None
        Previous iterate ``M_{k-1}``, None for ``k = 0``.
    M_ref : ndarray, shape (n, n)
        Reference mean, computed with many iterations.
    p : float | None
        Exponent of the power mean.

    Returns
    -------
    crit : dict of float
        Criteria defined in docs/design.md.
    """
    crit = {
        "dist_ref": float(distance_riemann(M, M_ref)),
        "grad_riemann": fixed_point_residual("riemann", X, M),
        "residual": fixed_point_residual(mean, X, M, p),
        "cost_excess": np.nan,
        "abs_update": np.nan,
        "rel_update": np.nan,
        "dist_update": np.nan,
    }
    if mean in COST_METRICS:
        dist = distance_functions[mean]
        cost = dist(X, M, squared=True).mean()
        cost_ref = dist(X, M_ref, squared=True).mean()
        crit["cost_excess"] = float(cost / cost_ref - 1)
    if M_prev is not None:
        crit["abs_update"] = _norm(M - M_prev)
        crit["rel_update"] = crit["abs_update"] / _norm(M_prev)
        crit["dist_update"] = float(distance_riemann(M, M_prev))
    return crit
