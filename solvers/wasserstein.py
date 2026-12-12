from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "wasserstein"
    # the mean of matrices with a common kernel is singular: M^-1/2 fails
    kernels = ("none", "independent")
