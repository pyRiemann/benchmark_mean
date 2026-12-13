import importlib.util
from pathlib import Path

import numpy as np
from benchopt.utils.run_context import RunContext


def _dataset(name, **params):
    path = Path(__file__).parents[1] / "datasets" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    dataset = module.Dataset.get_instance(**params)
    with RunContext(
        objective="dummy", dataset=dataset, solver="dummy", repetition=0
    ):
        return dataset.get_data()


def test_masks_cover_all_electrodes():
    params = {"subject": 1, "estimator": "scm", "n_matrices": 8}
    data = _dataset(
        "masked", source="simulated", n_groups=4, keep=0.5, **params
    )
    X, masks = data["X"], data["masks"]
    assert len(masks) == len(X)
    assert len({m.tobytes() for m in masks}) == 4
    for m in masks:
        assert m.shape == (8, 4)
        np.testing.assert_array_equal(m.T @ m, np.eye(4))
    assert (sum(m @ m.T for m in masks[:4]).diagonal() > 0).all()


def test_simulated_kernels():
    params = {"n_matrices": 5, "n_channels": 6, "scale": 1.0, "cond": 10.0}
    for kernel, rank in [("none", 6), ("common", 5), ("independent", 3)]:
        X = _dataset("simulated", kernel=kernel, sigma=1.0, **params)["X"]
        eigvals = np.linalg.eigvalsh(X)
        assert ((eigvals > 1e-10 * eigvals[:, -1:]).sum(axis=1) == rank).all()


def test_gaussian_outliers():
    from pyriemann.geometry.distance import distance_riemann
    from pyriemann.geometry.mean import mean_riemann

    X = _dataset(
        "gaussian",
        n_matrices=20,
        n_channels=4,
        class_sep=0.0,
        class_disp=0.25,
        outlier_fraction=0.2,
    )["X"]
    assert X.shape == (20, 4, 4)
    assert (np.linalg.eigvalsh(X)[:, 0] > 0).all()
    d = distance_riemann(X, mean_riemann(X[:16]))
    assert d[16:].min() > d[:16].max()
