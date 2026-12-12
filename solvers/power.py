from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "power"
    parameters = {"p": [-0.5, 0.5]}  # p=0 is mean_riemann
    test_config = {"p": 0.5}
    tol_name = "zeta"
    mean_params = ("p",)
