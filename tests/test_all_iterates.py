import warnings

import numpy as np
import pytest
from pyriemann.datasets import make_matrices
from pyriemann.geometry.mean import mean_alm, mean_bmp, mean_cheap

from benchmark_utils.all_iterates import stop, trace

MEANS = {"alm": mean_alm, "bmp": mean_bmp, "cheap": mean_cheap}


@pytest.mark.parametrize(
    "method, tol, weighted",
    [
        ("alm", 1e-14, False),
        ("bmp", 1e-7, False),
        ("bmp", 1e-7, True),
        ("cheap", 1e-7, False),
        ("cheap", 1e-7, True),
    ],
)
def test_trace_reproduces_pyriemann(method, tol, weighted):
    """With the criterion of pyRiemann master, the traced loop returns the
    mean computed by pyRiemann (default tol, maxiter of 20)"""
    rs = np.random.RandomState(0)
    X = make_matrices(4, 3, "spd", rs)
    w = 1 + rs.rand(4) if weighted else None
    crit, means = trace(method, X, w, n_iter=20)
    k = stop(crit["first"], tol)
    kwargs = {} if w is None else {"sample_weight": w}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # "Convergence not reached"
        M = MEANS[method](X, tol=tol, maxiter=20, **kwargs)
    assert np.allclose(M, means[19 if k is None else k], rtol=1e-12, atol=0)


def test_zero_first_weight_stops_bmp_early():
    """With a zero first weight, M_0 is the mean of the others after one
    step and stays there: the criterion on M_0 stops while the other
    iterates still move"""
    rs = np.random.RandomState(0)
    X = make_matrices(4, 3, "spd", rs, evals_low=1e-3, evals_high=1e3)
    w = np.r_[0, 1 + rs.rand(3)]
    crit, _ = trace("bmp", X, w, n_iter=6)
    assert crit["first"][1] < 1e-14
    assert crit["spread_progression_max"][1] > 1e-6
    assert crit["spread_progression_mean"][1] > 1e-6
