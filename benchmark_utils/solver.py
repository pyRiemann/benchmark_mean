import warnings

import numpy as np
from benchopt import BaseSolver
from benchopt.stopping_criterion import StoppingCriterion
from pyriemann.geometry.mean import mean_functions

from benchmark_utils.criteria import is_pd, stack_criteria


class EveryIterate(StoppingCriterion):
    """Evaluate every recorded iterate: the replay of the record ends the run."""

    def check_convergence(self, objective_list):
        return False, 0.0


class MeanSolver(BaseSolver):
    """Record the iterates of one run of ``mean_functions[mean]`` of pyRiemann.

    The mean runs once, ``ref_maxiter`` iterations, and its ``callback``
    records every iterate (branch ``feature/mean-callback`` of the fork
    sylvchev/pyRiemann). ``run`` then replays them, and benchopt evaluates
    each of them. ``mean`` is the key of the mean in
    ``pyriemann.geometry.mean.mean_functions``, the solver name by default.
    """

    sampling_strategy = "callback"
    stopping_criterion = EveryIterate(key_to_monitor="monitor")

    @staticmethod
    def get_next(stop_val):
        return stop_val + 1  # every iteration

    # tol=0 never stops before maxiter, a tol above ref_tol runs the stopping
    # rule of the mean; crit (step 1 of pyRiemann#429) is passed to pyRiemann
    # only when set
    parameters = {"tol": [0.0], "crit": [None]}

    mean = None  # key of the mean, None for the solver name
    tol_name = "tol"  # name of the tolerance parameter of the mean
    mean_params = ()  # solver parameters forwarded to the mean
    ref_maxiter = 500  # iterations of the reference mean
    ref_tol = 0.0
    max_matrices = None  # skip larger datasets
    # kernels of the data (attribute kernel of the datasets) the mean accepts:
    # "none" (SPD), "independent" or "common" to all matrices
    kernels = ("none",)
    masked = False  # whether the mean takes masks, and only masked data

    def skip(self):
        kernel = self.dataset_.kernel
        if kernel not in self.kernels:
            return f"undefined for PSD inputs with {kernel} kernels"
        if getattr(self.dataset_, "masked", False) != self.masked:
            return "masked mean" if self.masked else "masked data"
        n_matrices = self.dataset_.n_matrices
        if self.max_matrices is not None and n_matrices > self.max_matrices:
            return f"too slow for n_matrices > {self.max_matrices}"

    def get_mean_params(self, X):
        """Parameters forwarded to the mean, also passed to the criteria."""
        return {k: getattr(self, k) for k in self.mean_params}

    def set_objective(self, X, masks=None):
        self.X, self.masks = X, masks
        self.mean = self.mean or self.name
        self.params = self.get_mean_params(X)
        iterates, stack_crit = self._trajectory(self.ref_tol)
        self.ref_iter, self.M_ref = self._reference(iterates)
        self.iterates, self.stack_crit = (
            self._trajectory(self.tol)
            if self.tol > self.ref_tol
            else (iterates, stack_crit)
        )

    def call_mean(self, maxiter, **kwargs):
        """Run the mean of pyRiemann."""
        return mean_functions[self.mean](self.X, maxiter=maxiter, **kwargs)

    def _mean(self, maxiter, tol, **kwargs):
        kwargs = {self.tol_name: tol, **self.params, **kwargs}
        if self.crit is not None:
            kwargs["crit"] = self.crit
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "Convergence not reached")
            # NaN of a breakdown, recorded by the criteria
            warnings.filterwarnings("ignore", "invalid value", RuntimeWarning)
            try:
                return self.call_mean(maxiter, **kwargs)
            except (ValueError, np.linalg.LinAlgError) as e:
                if isinstance(e, ValueError) and "positive" not in str(e):
                    raise
                return np.full(self.X.shape[1:], np.nan)  # breakdown

    def _valid(self, M):
        """Whether M is finite, and positive definite on SPD inputs."""
        if self.dataset_.kernel == "none":
            return is_pd(M)
        return np.isfinite(M).all()

    def _trajectory(self, tol):
        """Iterates ``M_0, ..., M_K`` of one run, ``K <= ref_maxiter``.

        ``M_k`` is the mean returned with ``maxiter=k``. A run that returns
        early ends with its last iterate repeated, as the mean returns it for
        any larger ``maxiter``. A breakdown (an iterate not valid, NaN when
        the mean raises) ends the trajectory.

        Returns
        -------
        means : list of ndarray, shape (n, n)
            Iterates ``M_0, ..., M_K``.
        stack_crit : list of dict
            ``stack_criteria`` of the iterates that ALM, BMP and cheap pass to
            the callback, for ``k >= 1``; empty dicts otherwise.
        """
        means, stack_crit, last = [self._mean(0, tol)], [{}], [self.X]

        def record(M, iterates=None):
            means.append(M)
            if iterates is None:  # means other than ALM, BMP and cheap
                stack_crit.append({})
                return
            stack_crit.append(stack_criteria(iterates, last[0]))
            last[0] = iterates  # the last iterates only: K matrices each

        M = self._mean(self.ref_maxiter, tol, callback=record)
        if len(means) <= self.ref_maxiter:  # returned early, or raised
            means.append(M)
            # the iterates of the returned mean no longer move
            stack_crit.append(
                {
                    c: v if c == "spread_iteration" else 0.0
                    for c, v in stack_crit[-1].items()
                }
            )
        valid = [self._valid(M) for M in means]
        n = valid.index(False) + 1 if False in valid else len(means)
        return means[:n], stack_crit[:n]

    def _reference(self, iterates):
        """Number of iterations and reference mean: the last valid iterate."""
        k = len(iterates) - 1
        if not self._valid(iterates[k]):
            k = max(k - 1, 0)
        return k, iterates[k]

    def run(self, cb):
        # benchopt evaluates the current iterate at each call of cb
        for k in range(len(self.iterates)):
            self.k = k
            if not cb():
                break

    def get_result(self):
        k = self.k
        return {
            "M": self.iterates[k],
            "M_prev": self.iterates[k - 1] if k else None,
            "stack_crit": self.stack_crit[k],
            "M_ref": self.M_ref,
            "ref_iter": self.ref_iter,
            "mean": self.mean,
            "params": self.params,
        }
