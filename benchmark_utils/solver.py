import warnings

from benchopt import BaseSolver
from pyriemann.geometry.mean import mean_functions


class MeanSolver(BaseSolver):
    """Run ``mean_functions[name]`` of pyRiemann for ``maxiter=n_iter``.

    The solver name is the key of the mean in
    ``pyriemann.geometry.mean.mean_functions``.
    """

    sampling_strategy = "iteration"

    # tol=0 never stops before maxiter; crit (step 1 of pyRiemann#429) is
    # passed to pyRiemann only when set
    parameters = {"tol": [0.0], "crit": [None]}

    tol_name = "tol"  # name of the tolerance parameter of the mean
    mean_params = ()  # solver parameters forwarded to the mean
    ref_maxiter = 500  # iterations of the reference mean
    ref_tol = 0.0
    max_matrices = None  # skip larger datasets

    def skip(self):
        n_matrices = self.dataset_.n_matrices
        if self.max_matrices is not None and n_matrices > self.max_matrices:
            return f"too slow for n_matrices > {self.max_matrices}"

    def set_objective(self, X):
        self.X = X
        self.params = {k: getattr(self, k) for k in self.mean_params}
        self.M_ref = self._mean(self.ref_maxiter, self.ref_tol)

    def _mean(self, maxiter, tol):
        kwargs = {self.tol_name: tol, **self.params}
        if self.crit is not None:
            kwargs["crit"] = self.crit
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "Convergence not reached")
            return mean_functions[self.name](self.X, maxiter=maxiter, **kwargs)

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
            "mean": self.name,
            "params": self.params,
        }
