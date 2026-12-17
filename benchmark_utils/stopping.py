"""Where a stopping rule stops on a recorded trajectory, see
reports/convergence_criteria.py."""

import numpy as np

CRITERIA = (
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
)


def stop_at(k, err, crit, tol):
    """Stop of the rule ``crit <= tol`` on one trajectory, and the oracle.

    Parameters
    ----------
    k : ndarray, shape (n_points,)
        Iterations, increasing (benchopt samples them).
    err : ndarray, shape (n_points,)
        True error at each iteration.
    crit : ndarray, shape (n_points,)
        Criterion at each iteration (NaN where undefined, such as the
        update criteria at k = 0).
    tol : float
        Tolerance.

    Returns
    -------
    k_stop, err_stop : float
        First sampled iteration with ``crit <= tol`` and its error, NaN if
        the criterion never gets there.
    k_oracle : float
        First sampled iteration with ``err <= tol``, NaN if never.
    """
    below = np.flatnonzero(crit <= tol)
    oracle = np.flatnonzero(err <= tol)
    k_stop, err_stop = (
        (k[below[0]], err[below[0]])
        if len(below)
        else (
            np.nan,
            np.nan,
        )
    )
    return k_stop, err_stop, k[oracle[0]] if len(oracle) else np.nan
