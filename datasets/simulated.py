import numpy as np
from benchopt import BaseDataset
from pyriemann.geometry.base import expm


class Dataset(BaseDataset):
    """X_i = scale C^1/2 expm(sigma S_i) C^1/2, see docs/design.md.

    With ``kernel="common"``, X_i are projected on the average reference
    (rank n - 1, common kernel spanned by the vector of ones); with
    ``kernel="independent"``, on random subspaces of dimension n // 2.
    """

    name = "Simulated"

    parameters = {
        "n_matrices": [4, 20, 100],
        "n_channels": [4, 16, 64],
        "scale": [1e-12, 1.0, 1e6],
        "cond": [1e2, 1e6],
        "sigma": [1.0],
        "kernel": ["none", "common", "independent"],
    }

    test_config = {
        "n_matrices": 4,
        "n_channels": 3,
        "scale": 1.0,
        "cond": 10.0,
        "sigma": 1.0,
        "kernel": "none",
    }

    def get_data(self):
        rng = np.random.default_rng(self.get_seed(use_repetition=True))
        n = self.n_channels
        # C^1/2 with eigenvalues log-spaced in [cond^-1/2, cond^1/2]
        U, _ = np.linalg.qr(rng.standard_normal((n, n)))
        C12 = (U * np.geomspace(self.cond**-0.25, self.cond**0.25, n)) @ U.T
        G = rng.standard_normal((self.n_matrices, n, n))
        # Wigner matrices: spectrum of S_i in about [-2, 2]
        S = (G + G.transpose(0, 2, 1)) / np.sqrt(2 * n)
        X = self.scale * C12 @ expm(self.sigma * S) @ C12
        if self.kernel == "common":
            P = np.eye(n) - 1 / n  # average reference
            X = P @ X @ P
        elif self.kernel == "independent":
            Q, _ = np.linalg.qr(rng.standard_normal((len(X), n, n // 2)))
            P = Q @ Q.transpose(0, 2, 1)
            X = P @ X @ P
        return {"X": (X + X.transpose(0, 2, 1)) / 2}
