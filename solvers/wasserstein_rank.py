import numpy as np

from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    """Fixed-rank Wasserstein mean, ``mean_wasserstein(X, rank=...)``.

    ``rank="full"`` is ``n``, ``rank="data"`` the largest numerical rank of
    the matrices (``n - 1`` with average reference).
    """

    name = "wasserstein_rank"
    mean = "wasserstein"
    parameters = {"rank": ["full", "data"]}
    test_config = {"rank": "data", "dataset": {"kernel": "common"}}
    kernels = ("none", "independent", "common")

    def skip(self):
        if self.rank == "data" and self.dataset_.kernel == "none":
            return "SPD inputs: rank=data is rank=full"
        return super().skip()

    def get_mean_params(self, X):
        n = X.shape[-1]
        if self.rank == "full":
            return {"rank": n}
        eigvals = np.linalg.eigvalsh(X)
        tol = n * np.finfo(X.dtype).eps * eigvals[:, -1:]
        return {"rank": int((eigvals > tol).sum(axis=-1).max())}
