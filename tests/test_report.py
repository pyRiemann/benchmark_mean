import numpy as np
import pandas as pd
import pytest

from reports.convergence_criteria import floor, load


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
