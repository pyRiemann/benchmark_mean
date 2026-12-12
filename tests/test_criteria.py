import numpy as np
import pytest
from pyriemann.datasets import make_matrices
from pyriemann.geometry.mean import mean_functions

from benchmark_utils.criteria import criteria, fixed_point_residual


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
            assert crit_c[key] == pytest.approx(value, rel=1e-6)
