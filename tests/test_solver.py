from types import SimpleNamespace

import numpy as np
from pyriemann.datasets import make_matrices

from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "wasserstein"


def _solver(X, mean, kernel, ref_maxiter=500):
    solver = Solver.__new__(Solver)  # without benchopt run
    solver.__dict__["dataset_"] = SimpleNamespace(kernel=kernel)
    solver.X, solver.mean, solver.params, solver.crit = X, mean, {}, None
    solver.ref_maxiter = ref_maxiter
    return solver


def test_reference_is_last_valid_iterate():
    # rank-1 matrices with independent ranges: their Wasserstein barycenter
    # is singular, the full-rank mean breaks down
    Y = np.random.RandomState(1).standard_normal((4, 3, 1))
    solver = _solver(Y @ Y.mT, "wasserstein", "independent")
    k, M_ref = solver._reference()
    assert 0 < k < 500
    assert np.isfinite(M_ref).all()
    assert not np.isfinite(solver._mean(k + 1, 0.0)).all()


def test_reference_without_breakdown():
    X = make_matrices(4, 3, "spd", np.random.RandomState(0))
    k, _ = _solver(X, "riemann", "none", ref_maxiter=50)._reference()
    assert k == 50
