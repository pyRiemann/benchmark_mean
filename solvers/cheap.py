from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "cheap"
    # default maxiter of the mean: converged within 25 iterations, after
    # which rounding moves the mean of the iterates steadily (equal iterates
    # are all fixed points), up to 1e-9 in 500 iterations on Simulated
    ref_maxiter = 50
