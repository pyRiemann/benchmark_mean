import warnings

import numpy as np
from benchopt import BaseSolver
from pyriemann.geometry.mean import mean_functions

from benchmark_utils.criteria import is_pd


class MeanSolver(BaseSolver):
    """Run ``mean_functions[mean]`` of pyRiemann for ``maxiter=n_iter``.

    ``mean`` is the key of the mean in
    ``pyriemann.geometry.mean.mean_functions``, the solver name by default.
    """

    sampling_strategy = "iteration"

    # tol=0 never stops before maxiter; crit (step 1 of pyRiemann#429) is
    # passed to pyRiemann only when set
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
        self.ref_iter, self.M_ref = self._reference()

    def call_mean(self, maxiter, **kwargs):
        """Run the mean of pyRiemann."""
        return mean_functions[self.mean](self.X, maxiter=maxiter, **kwargs)

    def _mean(self, maxiter, tol):
        kwargs = {self.tol_name: tol, **self.params}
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

    def _reference(self):
        """Number of iterations and reference mean.

        After a breakdown, the reference is the last valid iterate.
        """
        M_ref = self._mean(self.ref_maxiter, self.ref_tol)
        if self._valid(M_ref):
            return self.ref_maxiter, M_ref
        # shortcut: bisection assumes that a breakdown is never recovered
        lo, hi = 0, self.ref_maxiter
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self._valid(self._mean(mid, self.ref_tol)):
                lo = mid
            else:
                hi = mid
        return lo, self._mean(lo, self.ref_tol)

    def run(self, n_iter):
        self.n_iter = n_iter
        self.M = self._mean(n_iter, self.tol)

    def get_result(self):
        # previous iterate for the update criteria, outside the timed run()
        M_prev = self._mean(self.n_iter - 1, self.tol) if self.n_iter else None
        return {
            "M": self.M,
            "M_prev": M_prev,
            "M_ref": self.M_ref,
            "ref_iter": self.ref_iter,
            "mean": self.mean,
            "params": self.params,
        }
