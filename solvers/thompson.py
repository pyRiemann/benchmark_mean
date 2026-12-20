from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "thompson"
    # sublinear convergence: the reference of 500 iterations is not
    # converged below about 1e-4
    ref_maxiter = 5000
