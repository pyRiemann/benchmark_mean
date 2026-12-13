from benchopt import BaseDataset

from benchmark_utils.real import random_subset, salinas_covariances


class Dataset(BaseDataset):
    """Window covariances of the Salinas hyperspectral image, see
    docs/design.md."""

    name = "Salinas"
    kernel = "none"

    parameters = {
        "n_components": [5, 16],
        "n_matrices": [20, 100, 200],
    }

    test_config = {"n_components": 5, "n_matrices": 20}

    def get_data(self):
        C = salinas_covariances(self.n_components)
        seed = self.get_seed(use_repetition=True)
        return {"X": random_subset(C, self.n_matrices, seed)}
