from benchopt import BaseDataset
from pyriemann.datasets import make_gaussian_blobs, make_outliers


class Dataset(BaseDataset):
    """Two Riemannian Gaussian blobs with outliers, see docs/design.md.

    ``make_gaussian_blobs`` draws ``n_matrices / 2`` matrices around each
    of two centers at distance ``class_sep`` (one cloud when 0), with
    dispersion ``class_disp``; the last ``outlier_fraction`` of them are
    replaced by ``make_outliers`` around the first center.
    """

    name = "RiemannianGaussian"
    kernel = "none"

    parameters = {
        "n_matrices": [20, 100, 200],
        # slice sampling of the eigenvalues is slow beyond n = 8
        "n_channels": [4, 8],
        "class_sep": [0.0, 2.0, 4.0],
        "class_disp": [0.25, 1.0],
        "outlier_fraction": [0.0, 0.05, 0.2],
    }

    test_config = {
        "n_matrices": 20,
        "n_channels": 3,
        "class_sep": 2.0,
        "class_disp": 0.25,
        "outlier_fraction": 0.05,
    }

    def get_data(self):
        seed = self.get_seed(use_repetition=True)
        X, _, centers = make_gaussian_blobs(
            self.n_matrices // 2,
            self.n_channels,
            class_sep=self.class_sep,
            class_disp=self.class_disp,
            return_centers=True,
            random_state=seed,
        )
        k = round(self.outlier_fraction * len(X))
        if k:
            X[-k:] = make_outliers(
                k,
                centers[0],
                self.class_disp,
                outlier_coeff=10,
                random_state=seed,
            )
        return {"X": X}
