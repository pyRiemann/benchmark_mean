"""Figure of the datasets: a view of the data and the spectra of the matrices.

The raw data are on Margaret, so the figure is made in two steps::

    python -m reports.dataset_figure extract datasets.npz      # on Margaret
    python -m reports.dataset_figure plot datasets.npz docs/report/datasets.png

``extract`` draws the matrices with the dataset classes of the benchmark
(seed 0, configurations of the grid) and keeps what the figure shows: one
view of the raw data or of a matrix per family, and the normalised spectra
of 20 matrices.
"""

import argparse
import importlib.util
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
N_SPECTRA = 20

# family -> (dataset module, parameters of the grid)
CONFIGS = {
    "Simulated": (
        "simulated",
        {
            "n_matrices": 20,
            "n_channels": 16,
            "scale": 1.0,
            "cond": 1e6,
            "sigma": 1.0,
            "kernel": "none",
        },
    ),
    "RiemannianGaussian": (
        "gaussian",
        {
            "n_matrices": 200,
            "n_channels": 8,
            "class_sep": 2.0,
            "class_disp": 1.0,
            "outlier_fraction": 0.05,
        },
    ),
    "BNCI2014_001": (
        "bnci",
        {"subject": 1, "estimator": "scm", "car": False, "n_matrices": 20},
    ),
    "Masked": (
        "masked",
        {
            "source": "BNCI2014_001",
            "subject": 1,
            "estimator": "scm",
            "n_matrices": 100,
            "n_groups": 4,
            "keep": 0.5,
        },
    ),
    "TEP": ("tep", {"faults": "none", "n_matrices": 20}),
    "BreizhCrops": ("breizhcrops", {"n_matrices": 20}),
    "Salinas": ("salinas", {"n_components": 16, "n_matrices": 20}),
    "NATOPS": ("natops", {"estimator": "scm", "n_matrices": 20}),
}


def get_data(module, **params):
    """Data of a benchmark dataset, outside a benchopt run."""
    spec = importlib.util.spec_from_file_location(
        f"datasets_{module}", ROOT / "datasets" / f"{module}.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    dataset = mod.Dataset.get_instance(**params)
    # get_seed needs a benchopt run; any fixed seed gives representative data
    dataset.get_seed = lambda **_: 0
    return dataset.get_data()


def spectra(X):
    """Eigenvalues of each matrix in decreasing order, divided by the largest."""
    w = np.linalg.eigvalsh(X)[:, ::-1]
    return w / w[:, :1]


def correlation(C):
    d = np.sqrt(np.diag(C))
    return C / np.outer(d, d)


def extract(out):
    import io
    import zipfile

    from scipy.io import loadmat
    from sklearn.decomposition import PCA

    from benchmark_utils import real

    res, data = {}, {}
    for fam, (module, params) in CONFIGS.items():
        data[fam] = get_data(module, **params)
        X = data[fam]["X"]
        if fam == "Masked":
            # spectra of the observed blocks M_i^T X_i M_i
            X = np.stack([m.T @ x @ m for x, m in zip(X, data[fam]["masks"])])
        res[f"{fam}/spectra"] = spectra(X[:N_SPECTRA])
        res[f"{fam}/cond"] = np.median(1 / spectra(X)[:, -1])
        print(fam, X.shape, f"median condition {res[f'{fam}/cond']:.2g}")

    # views of a matrix: correlations, NaN where the electrode is unobserved
    res["Simulated/view"] = correlation(data["Simulated"]["X"][0])
    res["BreizhCrops/view"] = correlation(data["BreizhCrops"]["X"][0])
    masked = data["Masked"]
    view = np.full_like(masked["X"][0], np.nan)
    seen = masked["masks"][0].argmax(axis=0)
    view[np.ix_(seen, seen)] = correlation(masked["X"][0])[np.ix_(seen, seen)]
    res["Masked/view"] = view

    # two clouds and outliers, first two principal axes of the tangent space
    from pyriemann.datasets import make_gaussian_blobs
    from pyriemann.tangentspace import TangentSpace

    _, params = CONFIGS["RiemannianGaussian"]
    X = data["RiemannianGaussian"]["X"]
    _, y = make_gaussian_blobs(
        params["n_matrices"] // 2,
        params["n_channels"],
        class_sep=params["class_sep"],
        class_disp=params["class_disp"],
        random_state=0,
    )
    k = round(params["outlier_fraction"] * len(X))
    y[-k:] = 2
    res["RiemannianGaussian/view"] = PCA(2).fit_transform(
        TangentSpace(metric="riemann").fit_transform(X)
    )
    res["RiemannianGaussian/labels"] = y

    # raw signals: first epoch or run, a few channels
    os.environ.setdefault("MOABB_DOWNLOAD_PROVIDER", "upstream")
    from moabb.datasets import BNCI2014_001
    from moabb.paradigms import MotorImagery

    epochs, _, _ = MotorImagery().get_data(
        BNCI2014_001(), subjects=[1], return_epochs=True
    )
    res["BNCI2014_001/view"] = epochs.get_data(picks=["C3", "Cz", "C4"])[0]
    res["BNCI2014_001/sfreq"] = epochs.info["sfreq"]
    tep = np.load(real.TEP_DIR / "TEP_FaultFree_Training.npz")
    res["TEP/view"] = tep["X"][tep["run"] == 1][0][:, [0, 8, 17, 21]].T
    with zipfile.ZipFile(real.download(real.NATOPS_URL, "NATOPS.zip")) as z:
        ts = io.TextIOWrapper(z.open("NATOPS_TRAIN.ts")).read()
    res["NATOPS/view"] = real.parse_ts(ts)[0][[0, 1, 2, 9]]

    # Salinas in false colours: bands near 640, 550 and 470 nm
    cube = loadmat(real.download(real.SALINAS_URL, "Salinas_corrected.mat"))[
        "salinas_corrected"
    ].astype(float)
    rgb = cube[:, :, [24, 15, 7]]
    lo, hi = np.percentile(rgb, [2, 98], axis=(0, 1))
    res["Salinas/view"] = (255 * np.clip((rgb - lo) / (hi - lo), 0, 1)).astype(
        np.uint8
    )
    np.savez_compressed(out, **res)


# colours of docs/report: see plot()
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
SERIES = ("#257de0", "#f47230", "#00b894")


def _traces(ax, Y, labels):
    Y = (Y - Y.mean(axis=1, keepdims=True)) / Y.std(axis=1, keepdims=True)
    for i, y in enumerate(Y):
        ax.plot(y - 4 * i, color=INK, lw=0.5)
    ax.set_yticks(-4 * np.arange(len(Y)), labels)
    ax.set_xticks([])


def plot(npz, out):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    d = np.load(npz)
    # diverging blue - neutral gray - red, for correlations
    cmap = LinearSegmentedColormap.from_list(
        "corr", ["#257de0", "#efefef", "#ec4647"]
    )
    cmap.set_bad("white")
    plt.rcParams.update(
        {
            "font.size": 7,
            "axes.edgecolor": "#c2c2c2",
            "axes.labelcolor": INK2,
            "xtick.color": INK2,
            "ytick.color": INK2,
            "axes.titlesize": 7,
            "axes.titlecolor": INK,
        }
    )
    fams = list(CONFIGS)
    fig, axes = plt.subplots(
        4, 4, figsize=(5.5, 5.6), gridspec_kw={"height_ratios": [1, 0.8] * 2}
    )
    for j, fam in enumerate(fams):
        ax, axs = axes[2 * (j // 4), j % 4], axes[2 * (j // 4) + 1, j % 4]
        n = d[f"{fam}/spectra"].shape[1]
        ax.set_title(fam)
        if fam in ("Simulated", "BreizhCrops", "Masked"):
            im = ax.imshow(d[f"{fam}/view"], cmap=cmap, vmin=-1, vmax=1)
            ax.set_xticks([])
            ax.set_yticks([])
            if fam == "Masked":
                cb = fig.colorbar(
                    im, ax=ax, fraction=0.046, pad=0.04, ticks=[-1, 0, 1]
                )
                cb.outline.set_visible(False)
                cb.set_label("correlation", color=INK2)
        elif fam == "RiemannianGaussian":
            xy, lab = d[f"{fam}/view"], d[f"{fam}/labels"]
            for c, name in enumerate(("class 1", "class 2", "outliers")):
                ax.scatter(
                    *xy[lab == c].T,
                    s=3,
                    color=SERIES[c],
                    label=name,
                    linewidths=0,
                )
            ax.legend(
                frameon=False,
                loc="upper center",
                bbox_to_anchor=(0.5, 0.0),
                ncol=3,
                fontsize=5.5,
                handletextpad=0,
                columnspacing=0.6,
                markerscale=2,
                labelcolor=INK2,
            )
            ax.set_xticks([])
            ax.set_yticks([])
        elif fam == "Salinas":
            ax.imshow(d[f"{fam}/view"].transpose(1, 0, 2))
            ax.set_xticks([])
            ax.set_yticks([])
        elif fam == "BNCI2014_001":
            _traces(ax, d[f"{fam}/view"], ["C3", "Cz", "C4"])
            ax.set_xlabel("4 s epoch")
        elif fam == "TEP":
            _traces(ax, d[f"{fam}/view"], ["x1", "x9", "x18", "x22"])
            ax.set_xlabel("one run, 500 samples")
        elif fam == "NATOPS":
            _traces(ax, d[f"{fam}/view"], ["d1", "d2", "d3", "d10"])
            ax.set_xlabel("one gesture, 51 samples")
        for s in ax.spines.values():
            s.set_visible(
                fam
                in (
                    "Simulated",
                    "BreizhCrops",
                    "Masked",
                    "Salinas",
                    "RiemannianGaussian",
                )
            )
        S = d[f"{fam}/spectra"]
        axs.semilogy(
            np.linspace(0, 1, n), S.T, color=SERIES[0], lw=0.5, alpha=0.5
        )
        axs.set_ylim(1e-12, 2)
        axs.set_yticks([1e-12, 1e-8, 1e-4, 1])
        axs.grid(axis="y", color=GRID, lw=0.5)
        cond = f"{float(d[f'{fam}/cond']):.0e}".replace("e+0", "e")
        axs.text(
            0.03,
            0.05,
            f"n = {n}, cond {cond.replace('e+', 'e')}",
            transform=axs.transAxes,
            color=INK2,
        )
        axs.set_xticks([0, 1], ["1", "n"])
        if j % 4:
            axs.set_yticklabels([])
        else:
            axs.set_ylabel(r"$\lambda_i / \lambda_1$")
        for s in ("top", "right"):
            axs.spines[s].set_visible(False)
    fig.tight_layout(h_pad=0.6, w_pad=0.4)
    fig.savefig(out, dpi=300)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("extract").add_argument("out")
    p = sub.add_parser("plot")
    p.add_argument("npz")
    p.add_argument("out")
    args = parser.parse_args()
    if args.cmd == "extract":
        extract(args.out)
    else:
        plot(args.npz, args.out)


if __name__ == "__main__":
    main()
