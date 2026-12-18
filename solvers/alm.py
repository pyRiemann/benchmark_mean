from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "alm"
    # tol and maxiter are forwarded to the recursion: cost k^(n_matrices-2)
    max_matrices = 4
    # tol of mean_alm; after convergence (20 to 30 iterations at 1e-8),
    # rounding moves the mean of the iterates steadily (equal iterates are
    # all fixed points), up to 2.2e-10 per iteration on Simulated: the
    # reference is taken after 50 iterations, as for bmp and cheap, instead
    # of the default maxiter of mean_alm (100)
    ref_maxiter, ref_tol = 50, 1e-14
