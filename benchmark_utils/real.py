"""Covariance matrices of real non-EEG data, cached outside the repository.

Downloads use the standard library; Margaret compute nodes may lack
internet, so build the caches on the login node first (docs/design.md).
"""

import io
import os
import zipfile
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from pyriemann.geometry.covariance import covariances

from benchmark_utils.eeg import CACHE_DIR

BREIZHCROPS_URL = (
    "https://github.com/thibaultdesurrel/wrapped_gaussians_SPD/raw/"
    "cbe07ddb71b4c9c82ad9c97a0fbe082e3e991bb6/expe_classification/"
    "Breizhcrops/cov_breizhcrops.npy"
)
SALINAS_URL = "https://zenodo.org/records/15771735/files/Salinas_corrected.mat"
NATOPS_URL = "https://www.timeseriesclassification.com/aeon-toolkit/NATOPS.zip"
TEP_DIR = Path(
    os.environ.get(
        "TEP_DIR", "/data/tau/iceberg_1/titanic_1/datasets/TEP_Rieth2017"
    )
)


def download(url, name):
    """Download ``url`` once into the cache, as ``name``.

    The file is written as ``<name>.part`` and renamed once complete, so
    that an interrupted download is not taken for a complete one.
    """
    path = CACHE_DIR / "downloads" / name
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(name + ".part")
        urlretrieve(url, part)
        part.rename(path)
    return path


def random_subset(C, n_matrices, seed):
    """At most ``n_matrices`` matrices of ``C``, drawn without replacement."""
    rng = np.random.default_rng(seed)
    return C[rng.choice(len(C), min(n_matrices, len(C)), replace=False)]


def parse_ts(text):
    """Series of a sktime ``.ts`` file of equal lengths, labels dropped.

    Returns
    -------
    X : ndarray, shape (n_series, n_dims, n_times)
    """
    lines = iter(text.splitlines())
    for line in lines:
        if line.strip().lower() == "@data":
            break
    return np.array(
        [
            [d.split(",") for d in line.strip().split(":")[:-1]]
            for line in lines
            if line.strip()
        ],
        dtype=float,
    )


def window_covariances(cube, n_components, window=9):
    """SCM of the pixels of non-overlapping windows of a PCA-reduced image.

    Parameters
    ----------
    cube : ndarray, shape (height, width, n_bands)
        Hyperspectral image.
    n_components : int
        Number of principal components kept.
    window : int
        Side of the square windows, in pixels.

    Returns
    -------
    C : ndarray, shape (n_windows, n_components, n_components)
    """
    from sklearn.decomposition import PCA

    h, w, b = cube.shape
    Z = PCA(n_components).fit_transform(cube.reshape(-1, b).astype(float))
    h, w = h // window * window, w // window * window
    Z = Z.reshape(cube.shape[0], cube.shape[1], -1)[:h, :w]
    Z = Z.reshape(h // window, window, w // window, window, -1)
    Z = Z.transpose(0, 2, 4, 1, 3).reshape(-1, n_components, window**2)
    return covariances(Z, estimator="scm")


def _cached(name, build):
    path = CACHE_DIR / f"{name}.npz"
    if path.exists():
        return np.load(path)["C"]
    C = build()
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, C=C)
    return C


def tep_covariances(faults="none"):
    """SCM of 420 runs of 500 samples of the Tennessee Eastman process.

    Simulations of Rieth et al. (2017), 52 variables in their own units.
    ``faults="none"``: fault-free training runs 1 to 420; ``"all"``:
    training runs 1 to 20 of the fault-free process and of each of the 20
    faults (onset at sample 20).
    """

    def build():
        def runs(stem, max_run):
            d = np.load(TEP_DIR / f"{stem}.npz")
            keep = d["run"] <= max_run
            return d["X"][keep]

        if faults == "none":
            X = runs("TEP_FaultFree_Training", 420)
        else:
            X = np.concatenate(
                [
                    runs("TEP_FaultFree_Training", 20),
                    runs("TEP_Faulty_Training", 20),
                ]
            )
        return covariances(X.transpose(0, 2, 1).astype(float), "scm")

    return _cached(f"TEP_{faults}", build)


def breizhcrops_covariances():
    """OAS covariances (13 x 13) of BreizhCrops, from the repository of
    de Surrel et al. (ICML 2025), cast from float32 to float64."""
    return _cached(
        "BreizhCrops",
        lambda: np.load(
            download(BREIZHCROPS_URL, "cov_breizhcrops.npy")
        ).astype(np.float64),
    )


def salinas_covariances(n_components):
    """Window covariances of the Salinas hyperspectral image (corrected,
    204 bands), see :func:`window_covariances`."""
    from scipy.io import loadmat

    def build():
        mat = loadmat(download(SALINAS_URL, "Salinas_corrected.mat"))
        return window_covariances(mat["salinas_corrected"], n_components)

    return _cached(f"Salinas_{n_components}", build)


def natops_covariances(estimator="scm"):
    """Covariances of the 360 series of UEA NATOPS (24 dimensions, 51
    samples), train and test sets together."""

    def build():
        with zipfile.ZipFile(download(NATOPS_URL, "NATOPS.zip")) as z:
            X = np.concatenate(
                [
                    parse_ts(io.TextIOWrapper(z.open(f"NATOPS_{s}.ts")).read())
                    for s in ("TRAIN", "TEST")
                ]
            )
        return covariances(X, estimator=estimator)

    return _cached(f"NATOPS_{estimator}", build)
