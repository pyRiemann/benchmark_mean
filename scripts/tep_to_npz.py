# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy", "pandas", "pyreadr"]
# ///
"""Convert an RData file of the Tennessee Eastman simulations to npz.

The TEP dataset reads ``TEP_FaultFree_Training.npz`` and
``TEP_Faulty_Training.npz`` from ``$TEP_DIR``. They come from the RData files
of the same names of Rieth et al. (2017), Harvard Dataverse,
doi:10.7910/DVN/6C3JR1::

    uv run scripts/tep_to_npz.py TEP_FaultFree_Training.RData \\
        $TEP_DIR/TEP_FaultFree_Training.npz

The npz holds ``X`` (runs, samples, 52 variables), and the ``run`` and
``fault`` numbers of each run.
"""

import argparse
from pathlib import Path

import numpy as np
import pyreadr


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("src", type=Path, help="RData file")
    parser.add_argument("dst", type=Path, help="npz file to write")
    args = parser.parse_args()

    (df,) = pyreadr.read_r(args.src).values()
    df = df.sort_values(["faultNumber", "simulationRun", "sample"])
    var = [c for c in df.columns if c.startswith(("xmeas", "xmv"))]
    assert len(var) == 52, f"expected 52 variables, got {len(var)}"
    n_samples = df["sample"].nunique()
    X = df[var].to_numpy(float).reshape(-1, n_samples, 52)
    run = df["simulationRun"].to_numpy()[::n_samples].astype(int)
    fault = df["faultNumber"].to_numpy()[::n_samples].astype(int)
    np.savez(args.dst, X=X, run=run, fault=fault)
    print(f"{args.dst}: X {X.shape}, runs {run.min()} to {run.max()}")


if __name__ == "__main__":
    main()
