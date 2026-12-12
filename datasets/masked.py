import numpy as np
from benchopt import BaseDataset
from pyriemann.datasets import make_matrices

from benchmark_utils.eeg import bnci_covariances


class Dataset(BaseDataset):
    """Covariances with masks: pseudo-datasets of different electrodes.

    The matrices are split into ``n_groups`` pseudo-datasets, each one
    observing a window of ``keep * n`` electrodes of a random permutation,
    the windows covering all electrodes. See docs/design.md.
    """

    name = "Masked"

    parameters = {
        "source": ["BNCI2014_001"],
        "subject": [1, 2, 3],
        "estimator": ["scm"],
        "n_matrices": [100, 576],
        "n_groups": [4],
        "keep": [0.5, 0.8],
    }

    # simulated SPD matrices of size 8, without MOABB
    test_config = {
        "source": "simulated",
        "subject": 1,
        "estimator": "scm",
        "n_matrices": 8,
        "n_groups": 4,
        "keep": 0.5,
    }

    kernel = "none"
    masked = True

    def get_data(self):
        rng = np.random.default_rng(self.get_seed(use_repetition=True))
        if self.source == "simulated":
            X = make_matrices(self.n_matrices, 8, "spd", rng.integers(2**31))
        else:
            X = bnci_covariances(self.subject, self.estimator)
            n_matrices = min(self.n_matrices, len(X))
            X = X[rng.choice(len(X), n_matrices, replace=False)]
        n = X.shape[-1]
        perm = rng.permutation(n)
        start = np.linspace(0, n, self.n_groups, endpoint=False).astype(int)
        n_keep = max(2, round(self.keep * n), -(-n // self.n_groups))
        eye = np.eye(n)
        group_masks = [
            eye[:, np.sort(perm[(s + np.arange(n_keep)) % n])] for s in start
        ]
        masks = [group_masks[i % self.n_groups] for i in range(len(X))]
        return {"X": X, "masks": masks}
