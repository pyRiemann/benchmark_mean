"""Covariance matrices of real EEG, cached outside the repository."""

import os
from pathlib import Path

import numpy as np
from pyriemann.geometry.covariance import covariances

# cache of the covariances, outside the repository
CACHE_DIR = Path(
    os.environ.get(
        "BENCHMARK_MEAN_CACHE",
        Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
        / "benchmark_mean",
    )
)


def bnci_covariances(subject, estimator="scm", car=False):
    """Covariances of the epochs of BNCI2014_001, cached in an npz file.

    Epochs of the motor imagery paradigm of MOABB (22 EEG electrodes, 8-32
    Hz, 4 s), 576 per subject, in V^2.

    Parameters
    ----------
    subject : int
        Subject, from 1 to 9.
    estimator : str
        Covariance estimator of pyRiemann: "scm", "oas" or "lwf".
    car : bool
        Common average reference of the epochs: SCM covariances of rank
        n - 1, shrinkage estimators remain SPD.

    Returns
    -------
    C : ndarray, shape (576, 22, 22)
        Covariance matrices.
    """
    path = CACHE_DIR / f"BNCI2014_001_{subject}_{estimator}_car{car:d}.npz"
    if path.exists():
        return np.load(path)["C"]
    # read the local copies of MNE_DATA instead of downloading from NEMAR
    os.environ.setdefault("MOABB_DOWNLOAD_PROVIDER", "upstream")
    from moabb.datasets import BNCI2014_001  # dependency group eeg
    from moabb.paradigms import MotorImagery

    X, _, _ = MotorImagery().get_data(BNCI2014_001(), subjects=[subject])
    if car:
        X = X - X.mean(axis=1, keepdims=True)
    C = covariances(X, estimator=estimator)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, C=C)
    return C
