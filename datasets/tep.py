from benchopt import BaseDataset

from benchmark_utils.real import TEP_DIR, random_subset, tep_covariances

if not TEP_DIR.exists():  # data on Margaret only: not installed elsewhere
    raise ImportError(f"TEP data not found in {TEP_DIR} (set TEP_DIR)")


class Dataset(BaseDataset):
    """SCM of runs of the Tennessee Eastman process, see docs/design.md."""

    name = "TEP"
    kernel = "none"

    parameters = {
        "faults": ["none", "all"],
        "n_matrices": [20, 100, 200],
    }

    test_config = {"faults": "none", "n_matrices": 20}

    def get_data(self):
        C = tep_covariances(self.faults)
        seed = self.get_seed(use_repetition=True)
        return {"X": random_subset(C, self.n_matrices, seed)}
