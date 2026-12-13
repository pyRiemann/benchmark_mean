import numpy as np
from pyriemann.geometry.mean import nanmean_riemann

from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    """Masked Riemannian mean of matrices whose unobserved entries are NaN."""

    name = "nanmean_riemann"
    masked = True
    # 500 iterations leave the mean of keep=0.5 at d_R ~ 0.1 of its limit
    ref_maxiter = 20000
    test_config = {"dataset": {"name": "Masked"}}

    def set_objective(self, X, masks):
        # NaN outside the electrodes of the mask
        observed = np.array([m.sum(axis=1) > 0 for m in masks])
        self.X_nan = np.where(
            observed[:, :, None] & observed[:, None, :], X, np.nan
        )
        super().set_objective(X, masks)

    def call_mean(self, maxiter, **kwargs):
        return nanmean_riemann(self.X_nan, maxiter=maxiter, **kwargs)
