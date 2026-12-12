from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "alm"
    # tol and maxiter are forwarded to the recursion: cost k^(n_matrices-2)
    max_matrices = 4
    ref_maxiter, ref_tol = 100, 1e-14  # defaults of mean_alm
