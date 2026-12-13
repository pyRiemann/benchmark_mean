from pyriemann.geometry.mean import maskedmean_riemann

from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "maskedmean_riemann"
    masked = True
    # 500 iterations leave the mean of keep=0.5 at d_R ~ 0.1 of its limit
    ref_maxiter = 20000
    test_config = {"dataset": {"name": "Masked"}}

    def call_mean(self, maxiter, **kwargs):
        return maskedmean_riemann(
            self.X, self.masks, maxiter=maxiter, **kwargs
        )
