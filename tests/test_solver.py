from types import SimpleNamespace

import numpy as np
import pytest
from pyriemann.datasets import make_matrices

from benchmark_utils.all_iterates import trace
from benchmark_utils.solver import MeanSolver


class Solver(MeanSolver):
    name = "wasserstein"


def _solver(X, mean, kernel, ref_maxiter=500):
    solver = Solver.__new__(Solver)  # without benchopt run
    solver.__dict__["dataset_"] = SimpleNamespace(kernel=kernel)
    solver.X, solver.mean, solver.params, solver.crit = X, mean, {}, None
    solver.ref_maxiter = ref_maxiter
    return solver


def test_trajectory_records_every_iterate():
    X = make_matrices(4, 3, "spd", np.random.RandomState(0))
    solver = _solver(X, "riemann", "none", ref_maxiter=20)
    iterates, stack_crit = solver._trajectory(0.0)
    assert stack_crit == [{}] * 21  # no iterates passed by mean_riemann
    assert len(iterates) == 21
    for k in (0, 1, 7, 20):
        np.testing.assert_allclose(iterates[k], solver._mean(k, 0.0))


def test_trajectory_repeats_the_last_iterate_of_an_early_return():
    # the mean returns the same matrix for any larger maxiter
    X = make_matrices(3, 3, "spd", np.random.RandomState(0))
    solver = _solver(X, "alm", "none", ref_maxiter=100)
    iterates, stack_crit = solver._trajectory(1e-14)
    assert len(iterates) < 101
    np.testing.assert_array_equal(iterates[-1], iterates[-2])
    # whose iterates no longer move
    assert stack_crit[-1]["spread_progression_max"] == 0
    assert (
        stack_crit[-1]["spread_iteration"]
        == (stack_crit[-2]["spread_iteration"])
    )


@pytest.mark.parametrize("mean", ["bmp", "cheap"])
def test_trajectory_records_the_criteria_of_the_iterates(mean):
    # as the all-iterates study, which replays the loops of pyRiemann (not
    # alm: its run forwards tol=0 and maxiter to the recursion)
    X = make_matrices(4, 3, "spd", np.random.RandomState(0))
    solver = _solver(X, mean, "none", ref_maxiter=4)
    iterates, stack_crit = solver._trajectory(0.0)
    crit, means = trace(mean, X, n_iter=4)
    assert len(stack_crit) == len(iterates) == 5
    assert stack_crit[0] == {}
    np.testing.assert_allclose(iterates[1:], means, rtol=1e-10)
    study = {"first_update": "first"}
    for k in range(1, 5):
        for c, value in stack_crit[k].items():
            assert value == pytest.approx(
                crit[study.get(c, c)][k - 1], rel=1e-6, abs=1e-12
            )


def test_reference_is_last_valid_iterate():
    # rank-1 matrices with independent ranges: their Wasserstein barycenter
    # is singular, the full-rank mean breaks down
    Y = np.random.RandomState(1).standard_normal((4, 3, 1))
    solver = _solver(Y @ Y.mT, "wasserstein", "independent")
    iterates, _ = solver._trajectory(0.0)
    k, M_ref = solver._reference(iterates)
    assert 0 < k < 500
    assert len(iterates) == k + 2  # ends with the breakdown
    assert np.isfinite(M_ref).all()
    assert not solver._valid(iterates[-1])


def test_reference_without_breakdown():
    X = make_matrices(4, 3, "spd", np.random.RandomState(0))
    solver = _solver(X, "riemann", "none", ref_maxiter=50)
    k, _ = solver._reference(solver._trajectory(0.0)[0])
    assert k == 50


def test_run_replays_the_iterates_until_benchopt_stops():
    solver = _solver(None, "riemann", "none")
    solver.iterates = [k * np.eye(2) for k in range(1, 6)]
    solver.stack_crit = [{}] * 5
    solver.M_ref, solver.ref_iter = solver.iterates[-1], 4
    results = []

    def cb():  # benchopt's callback evaluates the result, then may stop
        results.append(solver.get_result())
        return len(results) < 3

    solver.run(cb)
    assert [r["M"][0, 0] for r in results] == [1, 2, 3]
    assert results[0]["M_prev"] is None
    assert results[0]["stack_crit"] == {}
    assert results[2]["M_prev"][0, 0] == 2
