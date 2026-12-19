"""Cost of spread_iteration in spectral and Frobenius norm (pyRiemann#534).

Times one outer iteration of mean_alm, mean_bmp and mean_cheap, as reproduced
in ``benchmark_utils/all_iterates.py``, against the spread of the new iterates
around their mean in each norm, on one simulated case per mean and on the
first epochs of BNCI2014_001 if cached. Best of a few repeats; the numbers
depend on the machine.

    uv run python -m reports.spread_norm_cost
"""

import timeit
import warnings

import numpy as np

from benchmark_utils.all_iterates import STEPS, _rel
from benchmark_utils.eeg import CACHE_DIR, bnci_covariances
from reports.convergence_all_iterates import simulated


def cost(method, X):
    """Seconds per outer iteration, and per spread in each norm."""
    w = np.full(len(X), 1 / len(X))
    step = STEPS[method]
    M = step(X, w)
    Mbar = M.mean(axis=0)
    n_step = 1 if method == "alm" else 3
    t_step = min(timeit.repeat(lambda: step(X, w), number=n_step, repeat=3))
    times = [t_step / n_step]
    for norm in (2, "fro"):
        t = min(
            timeit.repeat(
                lambda norm=norm: _rel(M, Mbar, norm).max(),
                number=200,
                repeat=5,
            )
        )
        times.append(t / 200)
    return times


def main():
    warnings.simplefilter("ignore")
    cases = [
        (m, K, "simulated, 16 channels", 16)
        for m, K in (("alm", 4), ("bmp", 5), ("cheap", 4), ("cheap", 100))
    ]
    if (CACHE_DIR / "BNCI2014_001_1_scm_car0.npz").exists():
        cases.append(("cheap", 100, "BNCI2014_001, 22 channels", None))
    print(
        "| method | matrices | data | iteration (ms) | spectral (% of it.) "
        "| Frobenius (% of it.) |"
    )
    print("|---|---|---|---|---|---|")
    for method, K, data, n in cases:
        if n is None:
            X = bnci_covariances(1, "scm", False)[:K]
        else:
            X = simulated(K, n, 1e6, np.random.default_rng(0))
        t_step, t_2, t_fro = cost(method, X)
        print(
            f"| {method} | {K} | {data} | {t_step * 1e3:.1f} "
            f"| {t_2 / t_step:.3%} | {t_fro / t_step:.3%} |"
        )


if __name__ == "__main__":
    main()
