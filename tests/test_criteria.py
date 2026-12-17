import numpy as np
import pytest
from pyriemann.datasets import make_matrices
from pyriemann.geometry.distance import distance_wasserstein
from pyriemann.geometry.mean import mean_functions, mean_wasserstein

from benchmark_utils.criteria import (
    CRITERIA,
    bw_distance,
    bw_gradient,
    criteria,
    fixed_point_residual,
    masked_residuals,
    stack_criteria,
)


@pytest.mark.parametrize(
    "mean, kwargs",
    [
        ("riemann", {}),
        ("logdet", {}),
        ("wasserstein", {}),
        ("power", {"p": 0.5}),
        ("power", {"p": -0.5}),
    ],
)
def test_residual_zero_at_mean(mean, kwargs):
    X = make_matrices(6, 3, "spd", np.random.RandomState(0))
    tol = {"zeta" if mean == "power" else "tol": 1e-12}
    M = mean_functions[mean](X, maxiter=500, **tol, **kwargs)
    assert fixed_point_residual(mean, X, M, **kwargs) < 1e-8


def test_unit_free_criteria_scale_invariant():
    X = make_matrices(6, 3, "spd", np.random.RandomState(0))
    M_prev, M, M_ref = X[0], X[1], X.mean(axis=0)
    crit = criteria("logdet", X, M, M_prev, M_ref)
    c = 1e-12
    crit_c = criteria("logdet", c * X, c * M, c * M_prev, c * M_ref)
    for key, value in crit.items():
        if key == "abs_update":
            assert crit_c[key] == pytest.approx(c * value, rel=1e-6)
        else:
            assert crit_c[key] == pytest.approx(value, rel=1e-6, nan_ok=True)


def test_criteria_of_the_symmetric_parts():
    # solve-based means return slightly non-symmetric matrices, and
    # distance_riemann reads one triangle
    rs = np.random.RandomState(0)
    X = make_matrices(6, 3, "spd", rs)
    M_prev, M, M_ref = X[0], X[1], X.mean(axis=0)
    A = rs.standard_normal((3, 3))
    A = 1e-3 * (A - A.T)  # antisymmetric
    crit = criteria("logdet", X, M + A, M_prev - A, M_ref + A)
    expected = criteria("logdet", X, M, M_prev, M_ref)
    assert set(crit) == set(CRITERIA)
    assert crit.pop("asym") == pytest.approx(
        np.linalg.norm(A) / np.linalg.norm(M + A)
    )
    assert expected.pop("asym") < 1e-15  # rounding of make_matrices
    assert crit == pytest.approx(expected, rel=1e-9, nan_ok=True)


def test_stack_criteria():
    prev = make_matrices(3, 2, "spd", np.random.RandomState(0))
    iterates = prev.copy()
    iterates[1] = 3 * prev[1]  # only M_1 moves, by twice its norm
    crit = stack_criteria(iterates, prev)
    assert crit["first_update"] == 0
    assert crit["spread_progression_max"] == pytest.approx(2)
    assert crit["spread_progression_mean"] == pytest.approx(2 / 3)
    equal = np.repeat(prev[:1], 3, axis=0)
    assert stack_criteria(equal, prev)["spread_iteration"] < 1e-15


def test_criteria_pass_the_stack_criteria():
    # computed by the solver, which keeps only the last iterates
    X = make_matrices(3, 2, "spd", np.random.RandomState(0))
    M, M_ref = X[0], X.mean(axis=0)
    stack = {"spread_iteration": 0.5}
    crit = criteria("cheap", X, M, None, M_ref, stack_crit=stack)
    assert crit["spread_iteration"] == 0.5
    assert np.isnan(criteria("cheap", X, M, None, M_ref)["spread_iteration"])


def _car(X):
    P = np.eye(X.shape[-1]) - 1 / X.shape[-1]  # average reference, rank n-1
    return P @ X @ P


@pytest.mark.filterwarnings("ignore:Convergence not reached")
@pytest.mark.parametrize("rank", [None, 2, 3])
def test_bw_gradient_zero_at_wasserstein_mean(rank):
    X = make_matrices(6, 3, "spd", np.random.RandomState(0))
    if rank == 2:
        X = _car(X)  # common kernel: only the fixed-rank mean is defined
    M = mean_wasserstein(X, tol=0, maxiter=500, rank=rank)
    assert bw_gradient(X, M, rank) < 1e-10
    assert bw_gradient(X, X.mean(axis=0), rank) > 1e-3


def test_bw_distance():
    A, B = make_matrices(2, 3, "spd", np.random.RandomState(0))
    expected = distance_wasserstein(A, B) / np.sqrt(np.trace(B))
    assert bw_distance(A, B) == pytest.approx(expected, rel=1e-8)
    assert bw_distance(_car(A), _car(A), rank=2) < 1e-15


def test_psd_criteria_scale_invariant():
    X = _car(make_matrices(6, 3, "spd", np.random.RandomState(0)))
    M_prev, M, M_ref = X[0], X[1], X.mean(axis=0)
    crit = criteria("wasserstein", X, M, M_prev, M_ref, spd=False, rank=2)
    assert np.isnan(crit["grad_riemann"])
    c = 1e-12
    crit_c = criteria(
        "wasserstein", c * X, c * M, c * M_prev, c * M_ref, spd=False, rank=2
    )
    for key, value in crit.items():
        if key == "abs_update":
            assert crit_c[key] == pytest.approx(c * value, rel=1e-6)
        else:
            assert crit_c[key] == pytest.approx(value, rel=1e-6, nan_ok=True)


def test_masked_residuals():
    X = make_matrices(6, 4, "spd", np.random.RandomState(0))
    M = X.mean(axis=0)
    # masks of rank n: Karcher gradient
    residual, grad = masked_residuals(X, [np.eye(4)] * 6, M)
    assert residual == pytest.approx(fixed_point_residual("riemann", X, M))
    assert grad == pytest.approx(residual)
    eye = np.eye(4)
    masks = [eye[:, [0, 1, 2]], eye[:, [1, 2, 3]], eye[:, [0, 2, 3]]] * 2
    crit = criteria("maskedmean_riemann", X, M, X[0], X[1], masks=masks)
    c = 1e-12
    crit_c = criteria(
        "maskedmean_riemann", c * X, c * M, c * X[0], c * X[1], masks=masks
    )
    for key, value in crit.items():
        if key != "abs_update":
            assert crit_c[key] == pytest.approx(value, rel=1e-6, nan_ok=True)
