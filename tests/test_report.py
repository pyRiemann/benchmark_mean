import numpy as np
import pandas as pd
import pytest

from reports.convergence_criteria import corrected, floor, load


def _results(solver, n_iter, dist_ref):
    return pd.DataFrame(
        {
            "dataset_name": "Simulated[n_matrices=4]",
            "solver_name": solver,
            "idx_rep": 0,
            "stop_val": range(n_iter + 1),
            "objective_dist_ref": dist_ref,
        }
    )


def test_load_keeps_the_runs_of_the_last_path(tmp_path):
    # a rerun of some means replaces their whole runs, longer or shorter
    old, new = tmp_path / "old.parquet", tmp_path / "new.parquet"
    pd.concat(
        [
            _results("cheap[tol=0.0]", 5, 1.0),
            _results("riemann[tol=0.0]", 5, 1.0),
        ]
    ).to_parquet(old)
    _results("cheap[tol=0.0]", 3, 2.0).to_parquet(new)
    df = load([old, new])
    cheap = df[df["mean"] == "cheap"]
    assert cheap["stop_val"].tolist() == [0, 1, 2, 3]
    assert (cheap["dist_ref"] == 2.0).all()
    assert len(df[df["mean"] == "riemann"]) == 6


def test_floor_is_the_median_error_of_the_last_iterates():
    # the error stalls at 1e-9 with a lucky dip, and the last iterate is the
    # reference: the minimum would say 0
    err = np.r_[np.geomspace(1, 1e-9, 10), np.full(89, 1e-9), 0.0]
    err[95] = 1e-13
    assert floor(err) == pytest.approx(1e-9)
    assert np.isnan(floor(np.full(5, np.nan)))


def test_corrected_is_the_error_of_a_linear_convergence():
    # c_k = rho^k: the error after k, sum of the next steps, is
    # rho / (1 - rho) * c_k
    rho, k = 0.9, np.arange(6.0)
    c = rho**k
    out = corrected(k, c)
    assert np.isnan(out[0])  # no previous value
    np.testing.assert_allclose(out[1:], rho / (1 - rho) * c[1:])


def test_corrected_never_stops_without_contraction():
    # the criterion grows or stalls: inf; a gap in the iterations or a
    # zero previous value: NaN
    k = np.array([0.0, 1, 2, 3, 5, 6])
    c = np.array([1.0, 2.0, 2.0, 0.0, 0.5, 0.25])
    out = corrected(k, c)
    assert np.isinf(out[1]) and np.isinf(out[2])
    assert out[3] == 0.0  # exact convergence stops
    assert np.isnan(out[4])  # k 3 -> 5
    assert out[5] == pytest.approx(0.25)  # rho = 0.5
