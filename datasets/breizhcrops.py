from benchopt import BaseDataset

from benchmark_utils.real import breizhcrops_covariances, random_subset


class Dataset(BaseDataset):
    """Covariances of BreizhCrops (satellite time series), see
    docs/design.md."""

    name = "BreizhCrops"
    kernel = "none"

    parameters = {"n_matrices": [20, 100, 200]}

    test_config = {"n_matrices": 20}

    def get_data(self):
        C = breizhcrops_covariances()
        seed = self.get_seed(use_repetition=True)
        return {"X": random_subset(C, self.n_matrices, seed)}
