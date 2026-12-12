import moabb  # noqa: F401, dependency group eeg: without it, not installed
import numpy as np
from benchopt import BaseDataset

from benchmark_utils.eeg import bnci_covariances


class Dataset(BaseDataset):
    """Covariances of the EEG of BNCI2014_001, see docs/design.md."""

    name = "BNCI2014_001"

    parameters = {
        "subject": list(range(1, 10)),
        "estimator": ["scm", "oas", "lwf"],
        "car": [False, True],
        "n_matrices": [20, 100, 576],
    }

    test_config = {
        "subject": 1,
        "estimator": "scm",
        "car": False,
        "n_matrices": 20,
    }

    @property
    def kernel(self):
        # shrinkage makes the covariances of average-referenced epochs SPD
        return "common" if self.car and self.estimator == "scm" else "none"

    def get_data(self):
        C = bnci_covariances(self.subject, self.estimator, self.car)
        rng = np.random.default_rng(self.get_seed(use_repetition=True))
        idx = rng.choice(len(C), min(self.n_matrices, len(C)), replace=False)
        return {"X": C[idx]}
