"""Convergence criteria of means of SPD matrices, see docs/design.md."""

from functools import partial

import numpy as np
from pyriemann.geometry.base import invsqrtm, logm, powm, sqrtm
from pyriemann.geometry.distance import distance_functions, distance_riemann
from pyriemann.optimization.positive_semidefinite import (
    _closest_representative,
    _fixed_rank_factor,
)

# means minimizing the mean squared distance of their metric
COST_METRICS = ("riemann", "logdet", "wasserstein", "thompson")
CRITERIA = (
    "dist_ref",
    "grad_riemann",
    "grad_bw",
    "residual",
    "cost_excess",
    "abs_update",
    "rel_update",
    "dist_update",
    "first_update",
    "spread_iteration",
    "spread_progression_max",
    "spread_progression_mean",
    "min_eig",
    "asym",
)


def _norm(A):
    return float(np.linalg.norm(A, ord="fro"))


def _sym(M):
    return (M + M.T) / 2


def is_pd(M):
    """Whether M is numerically positive definite (finite, well-conditioned)."""
    if not np.isfinite(M).all():
        return False
    eigvals = np.linalg.eigvalsh(_sym(M))
    return eigvals[0] > len(eigvals) * np.finfo(M.dtype).eps * eigvals[-1]


def bw_distance(A, B, rank=None):
    """Bures-Wasserstein distance relative to ``B``, defined on PSD matrices.

    Parameters
    ----------
    A, B : ndarray, shape (n, n)
        PSD matrices of rank at most ``rank``.
    rank : int | None
        Rank of the factors, None for ``n``.

    Returns
    -------
    dist : float
        ``d_BW(A, B) / d_BW(B, 0)``, invariant to ``A -> c A, B -> c B``.
        Computed as the Procrustes distance ``min_Q || Y_A - Y_B Q ||_F``
        between factors ``A = Y_A Y_A^T``: unlike the trace formula, it is
        accurate near zero.
    """
    rank = rank or A.shape[-1]
    YA, YB = _fixed_rank_factor(A, rank), _fixed_rank_factor(B, rank)
    return _norm(YA - _closest_representative(YB, YA)) / _norm(YB)


def bw_gradient(X, M, rank=None):
    """Relative Bures-Wasserstein gradient of the Wasserstein cost.

    Parameters
    ----------
    X : ndarray, shape (n_matrices, n, n)
        PSD matrices.
    M : ndarray, shape (n, n)
        Current estimate of the mean, PSD of rank at most ``rank``.
    rank : int | None
        Rank of the mean, None for ``n``.

    Returns
    -------
    grad : float
        ``|| Y - mean_i X_i^{1/2} Q_i ||_F / || Y ||_F``, with ``M = Y Y^T``,
        ``Y`` of size ``n x rank`` and ``Q_i`` the polar factor of
        ``X_i^{1/2} Y``: the gradient of ``mean_i d_BW^2(Y Y^T, X_i) / 2``
        in the quotient geometry of fixed-rank PSD matrices, relative to
        ``d_BW(M, 0)``. Zero at the fixed point of ``mean_wasserstein``
        (full rank or ``rank``), invariant to ``X -> c X, M -> c M``.
    """
    n = M.shape[-1]
    Y = _fixed_rank_factor(M, rank or n)
    Yx = _fixed_rank_factor(X, n)
    return _norm(Y - _closest_representative(Yx, Y).mean(axis=0)) / _norm(Y)


def _rel_spectral(A, B):
    """Relative distance in spectral norm, as the criteria of pyRiemann."""
    norm = partial(np.linalg.norm, ord=2, axis=(-2, -1))
    return norm(A - B) / norm(B)


def stack_criteria(iterates, prev):
    """Criteria of pyRiemann#534 on the iterates of ALM, BMP and cheap.

    These means iterate on one matrix per input, ``M_i^k``, and return their
    arithmetic mean ``Mbar^k``.

    Parameters
    ----------
    iterates, prev : ndarray, shape (n_matrices, n, n)
        Iterates ``M_i^k`` and ``M_i^{k-1}``, the input matrices for
        ``k = 1``.

    Returns
    -------
    crit : dict of float
        In spectral norm, as pyRiemann: ``first_update``, the relative
        displacement of ``M_0`` (pyRiemann master); ``spread_iteration``, the
        largest relative distance of the ``M_i^k`` to ``Mbar^k`` (suggested
        by fph, adopted by #534); ``spread_progression_max`` and
        ``spread_progression_mean``, the largest and the mean relative
        displacement of the ``M_i`` (suggested by qbarthelemy).
    """
    progression = _rel_spectral(iterates, prev)
    spread = _rel_spectral(iterates, iterates.mean(axis=0))
    return {
        "first_update": float(progression[0]),
        "spread_iteration": float(spread.max()),
        "spread_progression_max": float(progression.max()),
        "spread_progression_mean": float(progression.mean()),
    }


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


def masked_residuals(X, masks, M):
    """Direction of the masked mean and gradient of the masked cost.

    Parameters
    ----------
    X : ndarray, shape (n_matrices, n, n)
        SPD matrices.
    masks : list of ndarray, shape (n, n_i)
        Semi-orthogonal masks ``U_i``.
    M : ndarray, shape (n, n)
        Current estimate of the mean.

    Returns
    -------
    residual : float
        ``|| M^{-1/2} J M^{-1/2} ||_F``, ``J`` being the direction of
        ``maskedmean_riemann``, ``mean_i U_i M_i^{1/2} L_i M_i^{1/2} U_i^T``
        with ``M_i = U_i^T M U_i`` and
        ``L_i = log(M_i^{-1/2} U_i^T X_i U_i M_i^{-1/2})``.
    grad : float
        ``|| M^{1/2} (mean_i U_i M_i^{-1/2} L_i M_i^{-1/2} U_i^T) M^{1/2} ||_F``,
        Riemannian gradient of the masked cost
        ``mean_i d_R^2(U_i^T M U_i, U_i^T X_i U_i) / 2`` in whitened
        coordinates. Both are invariant to ``X -> c X, M -> c M``, and equal
        for masks of rank n.
    """
    J, G = np.zeros_like(M), np.zeros_like(M)
    for x, u in zip(X, masks, strict=True):
        m = u.T @ M @ u
        m12, mm12 = sqrtm(m), invsqrtm(m)
        L = logm(mm12 @ u.T @ x @ u @ mm12)
        J += u @ m12 @ L @ m12 @ u.T
        G += u @ mm12 @ L @ mm12 @ u.T
    M12, Mm12 = sqrtm(M), invsqrtm(M)
    return _norm(Mm12 @ J @ Mm12) / len(X), _norm(M12 @ G @ M12) / len(X)


def masked_cost(X, masks, M):
    """Mean squared affine-invariant distance between masked matrices."""
    return np.mean(
        [
            distance_riemann(u.T @ M @ u, u.T @ x @ u, squared=True)
            for x, u in zip(X, masks, strict=True)
        ]
    )


def criteria(
    mean,
    X,
    M,
    M_prev,
    M_ref,
    spd=True,
    masks=None,
    p=None,
    rank=None,
    stack_crit=None,
):
    """Candidate stopping criteria and true error of an iterate.

    Parameters
    ----------
    mean : str
        Name of the mean, key of ``pyriemann.geometry.mean.mean_functions``.
    X : ndarray, shape (n_matrices, n, n)
        SPD or PSD matrices.
    M : ndarray, shape (n, n)
        Iterate ``M_k``.
    M_prev : ndarray, shape (n, n) | None
        Previous iterate ``M_{k-1}``, None for ``k = 0``.
    M_ref : ndarray, shape (n, n)
        Reference mean, computed with many iterations.
    spd : bool
        Whether X are SPD. Otherwise X are PSD: the affine-invariant criteria
        are NaN and the distances are Bures-Wasserstein.
    masks : list of ndarray, shape (n, n_i) | None
        Masks of the masked means.
    p : float | None
        Exponent of the power mean.
    rank : int | None
        Rank of the fixed-rank Wasserstein mean.
    stack_crit : dict of float | None
        ``stack_criteria`` of the iterates of ALM, BMP and cheap at this
        iterate, computed by the solver, which keeps only the last iterates.

    Returns
    -------
    crit : dict of float
        Criteria defined in docs/design.md, computed on the symmetric parts
        of the matrices, and ``asym``, the relative size of the antisymmetric
        part of ``M``. NaN after a breakdown of the mean (non-finite iterate,
        or not positive definite on SPD inputs) but ``min_eig`` and ``asym``.
    """
    crit = dict.fromkeys(CRITERIA, np.nan)
    if not np.isfinite(M).all():
        return crit  # breakdown of the mean
    # the means inverting with solve return slightly non-symmetric matrices,
    # and the distances read one triangle of them
    crit["asym"] = _norm(M - _sym(M)) / _norm(M)
    M, M_ref = _sym(M), _sym(M_ref)
    if M_prev is not None:
        M_prev = _sym(M_prev)
    eigvals = np.linalg.eigvalsh(M)
    crit["min_eig"] = float(eigvals[0] / eigvals[-1])
    if spd and not is_pd(M):
        return crit  # loss of positive definiteness
    crit.update(stack_crit or {})

    # affine-invariant geometry on SPD inputs, Bures-Wasserstein on PSD
    dist = distance_riemann if spd else partial(bw_distance, rank=rank)
    crit["dist_ref"] = float(dist(M, M_ref))
    crit["grad_bw"] = bw_gradient(X, M, rank)
    if spd:
        crit["grad_riemann"] = fixed_point_residual("riemann", X, M)
    if mean == "wasserstein" and (rank is not None or not spd):
        crit["residual"] = crit["grad_bw"]  # fixed point of the factors
    elif spd:
        crit["residual"] = fixed_point_residual(mean, X, M, p)
    if masks is not None:  # the masked cost replaces the Karcher cost
        crit["residual"], crit["grad_riemann"] = masked_residuals(X, masks, M)
        cost = masked_cost(X, masks, M) / masked_cost(X, masks, M_ref)
        crit["cost_excess"] = float(cost - 1)
    if mean in COST_METRICS and (spd or mean == "wasserstein"):
        cost_dist = distance_functions[mean]
        cost = cost_dist(X, M, squared=True).mean()
        cost_ref = cost_dist(X, M_ref, squared=True).mean()
        crit["cost_excess"] = float(cost / cost_ref - 1)
    if M_prev is not None:
        crit["abs_update"] = _norm(M - M_prev)
        crit["rel_update"] = crit["abs_update"] / _norm(M_prev)
        crit["dist_update"] = float(dist(M, M_prev))
    return crit
