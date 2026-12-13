import numpy as np

from benchmark_utils.stopping import stop_at


def test_stop_at():
    k = np.array([0, 1, 2, 4, 8])
    err = np.array([1, 1e-2, 1e-4, 1e-6, 1e-8])
    crit = np.array([np.nan, 1e-1, 1e-3, 1e-5, 1e-7])
    assert stop_at(k, err, crit, 1e-4) == (4, 1e-6, 2)
    assert np.isnan(stop_at(k, err, crit, 1e-9)).all()
