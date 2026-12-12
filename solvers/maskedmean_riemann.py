from pyriemann.geometry.mean import maskedmean_riemann

from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "maskedmean_riemann"
    masked = True
    test_config = {"dataset": {"name": "Masked"}}

    def call_mean(self, maxiter, **kwargs):
        return maskedmean_riemann(
            self.X, self.masks, maxiter=maxiter, **kwargs
        )
