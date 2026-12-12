from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "bmp"
    max_matrices = 6  # factorial cost of the recursion
