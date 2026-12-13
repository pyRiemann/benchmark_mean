"""Rounding floor of the two Wasserstein mean iterations on SPD inputs.

``mean_wasserstein`` iterates with the Wasserstein log and exp maps, which
apply ``invsqrtm(M)`` and solve a Lyapunov equation in ``M``: rounding is
amplified by about ``cond(M)``. ``mean_wasserstein(rank=n)`` iterates on a
factor of ``M`` without inverting it. Same matrices as the Simulated dataset
(``cond=1e6``, ``n_channels=16``, ``n_matrices=4``, ``sigma=1``).

    uv run python -m reports.wasserstein_floor
"""

import warnings

import numpy as np
from pyriemann.geometry.distance import distance_riemann
from pyriemann.geometry.mean import mean_wasserstein
from scipy.linalg import expm

from benchmark_utils.criteria import bw_distance


def simulated(n=16, n_matrices=4, cond=1e6, seed=0):
    rng = np.random.default_rng(seed)
    U, _ = np.linalg.qr(rng.standard_normal((n, n)))
    C12 = (U * np.geomspace(cond**-0.25, cond**0.25, n)) @ U.T
    G = rng.standard_normal((n_matrices, n, n))
    X = C12 @ expm((G + G.transpose(0, 2, 1)) / np.sqrt(2 * n)) @ C12
    return (X + X.transpose(0, 2, 1)) / 2


def main():
    warnings.simplefilter("ignore")  # "Convergence not reached" at tol=0
    X = simulated()
    n = X.shape[-1]
    print(
        "iteration       k  d_R(M_k, M_ref)  d_BW(M_k, M_ref) / d_BW(M_ref, 0)"
    )
    for label, kw in (("log/exp maps", {}), ("factor, rank=n", {"rank": n})):
        ref = mean_wasserstein(X, tol=0, maxiter=500, **kw)
        for k in (3, 6, 9, 20, 50, 100):
            M = mean_wasserstein(X, tol=0, maxiter=k, **kw)
            rel_bw = bw_distance(M, ref) / np.sqrt(np.trace(ref))
            print(
                f"{label:14s} {k:3d}  {distance_riemann(M, ref):15.1e}"
                f"  {rel_bw:15.1e}"
            )


if __name__ == "__main__":
    main()
