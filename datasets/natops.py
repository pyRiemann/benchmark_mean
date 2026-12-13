from benchopt import BaseDataset

from benchmark_utils.real import natops_covariances, random_subset


class Dataset(BaseDataset):
    """Covariances of the series of UEA NATOPS (motion capture), see
    docs/design.md."""

    name = "NATOPS"
    kernel = "none"

    parameters = {
        "estimator": ["scm", "oas"],
        "n_matrices": [20, 100, 200],
    }

    test_config = {"estimator": "oas", "n_matrices": 20}

    def get_data(self):
        C = natops_covariances(self.estimator)
        seed = self.get_seed(use_repetition=True)
        return {"X": random_subset(C, self.n_matrices, seed)}
