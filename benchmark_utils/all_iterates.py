"""Iterates of mean_alm, mean_bmp and mean_cheap, for pyRiemann #534.

These means iterate on one matrix per input, M_i^k, and return the arithmetic
mean of the iterates. pyRiemann does not return the iterates, so the outer
loops of pyRiemann master are reproduced here, one step at a time, with the
same calls to pyRiemann inside a step; ``tests/test_all_iterates.py`` checks
that they return the same means as pyRiemann.
"""

import numpy as np
from pyriemann.geometry.base import invsqrtm, sqrtm
from pyriemann.geometry.geodesic import geodesic_riemann
from pyriemann.geometry.mean import mean_alm, mean_bmp, mean_logeuclid

CRITERIA = (
    "first",
    "spread_progression_max",
    "spread_progression_mean",
    "mean",
    "spread_iteration",
    "spread_iteration_fro",
)


def _others(i, n_matrices):
    """Indices of the other matrices, in the order of pyRiemann."""
    return np.mod(np.arange(i, i + n_matrices - 1) + 1, n_matrices)


def step_alm(M, w=None):
    """One outer iteration of mean_alm (weights are not supported).

    pyRiemann forwards tol and maxiter to the inner means; they get their
    default values here, which is the same as calling mean_alm with defaults.
    """
    return np.stack([mean_alm(M[_others(i, len(M))]) for i in range(len(M))])


def step_bmp(M, w):
    """One outer iteration of mean_bmp, w being normalized weights."""
    Mnew = np.empty_like(M)
    for i in range(len(M)):
        if w[i] == 1:  # other weights are zero
            Mnew[i] = M[i]
            continue
        others = _others(i, len(M))
        Mnew[i] = geodesic_riemann(
            M[i],
            mean_bmp(M[others], sample_weight=w[others]),
            alpha=np.sum(w[others]),
        )
    return Mnew


def step_cheap(M, w):
    """One outer iteration of mean_cheap, w being normalized weights."""
    M12, Mm12 = sqrtm(M), invsqrtm(M)
    return np.stack(
        [
            M12[i]
            @ mean_logeuclid(Mm12[i] @ M @ Mm12[i], sample_weight=w)
            @ M12[i]
            for i in range(len(M))
        ]
    )


STEPS = {"alm": step_alm, "bmp": step_bmp, "cheap": step_cheap}


def _rel(A, B, ord=2):
    """Relative distance, in spectral norm by default as in pyRiemann."""
    return np.linalg.norm(A - B, ord=ord, axis=(-2, -1)) / np.linalg.norm(
        B, ord=ord, axis=(-2, -1)
    )


def trace(method, X, w=None, n_iter=50):
    """Run n_iter outer iterations and record the criteria at each one.

    Parameters
    ----------
    method : {"alm", "bmp", "cheap"}
        Mean.
    X : ndarray, shape (n_matrices, n, n)
        SPD matrices.
    w : None | ndarray, shape (n_matrices,)
        Weights, normalized here; None for uniform weights.
    n_iter : int
        Number of outer iterations.

    Returns
    -------
    crit : dict of ndarray, shape (n_iter,)
        At iteration k (from 1), in spectral norm: "first", the relative
        displacement of M_0 (pyRiemann master); "spread_progression_max"
        and "spread_progression_mean", the largest and the mean relative
        displacement of the M_i (suggested by qbarthelemy in #534, the
        largest being the first version of #534); "mean", the relative
        displacement of the returned mean Mbar; "spread_iteration", the
        largest relative distance of the M_i^k to Mbar^k (suggested by fph,
        adopted by #534); and "spread_iteration_fro", the same in Frobenius
        norm (asked by qbarthelemy in #534, cheaper to compute).
    means : ndarray, shape (n_iter, n, n)
        Returned means Mbar^k, the arithmetic means of the iterates.
    """
    w = np.full(len(X), 1 / len(X)) if w is None else np.asarray(w) / np.sum(w)
    step = STEPS[method]
    M, Mbar = X, X.mean(axis=0)
    crit = {c: np.empty(n_iter) for c in CRITERIA}
    means = np.empty((n_iter, *X.shape[1:]))
    for k in range(n_iter):
        Mnew = step(M, w)
        Mbar_new = Mnew.mean(axis=0)
        progression = _rel(Mnew, M)
        crit["first"][k] = progression[0]
        crit["spread_progression_max"][k] = progression.max()
        crit["spread_progression_mean"][k] = progression.mean()
        crit["mean"][k] = _rel(Mbar_new, Mbar)
        crit["spread_iteration"][k] = _rel(Mnew, Mbar_new).max()
        crit["spread_iteration_fro"][k] = _rel(Mnew, Mbar_new, "fro").max()
        M, Mbar = Mnew, Mbar_new
        means[k] = Mbar
    return crit, means


def stop(crit, tol):
    """Index of the iterate returned by pyRiemann's loop, None at maxiter.

    pyRiemann computes the criterion after each step and returns the mean of
    the new iterates as soon as it is below tol.
    """
    below = np.flatnonzero(crit < tol)
    return int(below[0]) if len(below) else None
