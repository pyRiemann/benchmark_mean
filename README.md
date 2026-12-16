# benchmark_mean

Benchopt benchmark for mean of positive-definite matrices.

It compares the convergence and the stopping criteria of the iterative means
of [pyRiemann](https://github.com/pyRiemann/pyRiemann) (Riemann, log-det,
Wasserstein, Thompson, power, ALE, ALM, BMP, cheap, masked) across numbers
of matrices, dimensions, conditionings and scale factors, on SPD and PSD
inputs, simulated and real EEG covariances
([pyRiemann#429](https://github.com/pyRiemann/pyRiemann/issues/429)).
Each mean runs with `tol=0` for a number of iterations chosen by
[benchopt](https://benchopt.github.io), and the objective records several
candidate criteria and the distance to a reference mean along the
iterations. See [docs/design.md](docs/design.md).

[docs/convergence-all-iterates.md](docs/convergence-all-iterates.md)
compares stopping criteria on all iterates of `mean_alm`, `mean_bmp` and
`mean_cheap` ([pyRiemann#534](https://github.com/pyRiemann/pyRiemann/pull/534)),
outside benchopt: `uv run python -m reports.convergence_all_iterates`.

## Install

Dependencies are managed by [uv](https://docs.astral.sh/uv/)
(`pyproject.toml`, `uv.lock`); `benchopt install` and its conda
environments are not needed.

```bash
git clone https://github.com/pyRiemann/benchmark_mean
cd benchmark_mean
uv sync
# for the real EEG datasets (MOABB, data of BNCI2014_001 in MNE_DATA)
uv sync --group eeg
```

The TEP dataset reads `TEP_FaultFree_Training.npz` and
`TEP_Faulty_Training.npz` from `$TEP_DIR`. Convert the RData files of the
same names (Rieth et al., 2017, Harvard Dataverse,
[doi:10.7910/DVN/6C3JR1](https://doi.org/10.7910/DVN/6C3JR1)) with
`uv run scripts/tep_to_npz.py <file>.RData $TEP_DIR/<file>.npz`.

## Run

`benchopt run` uses the current environment by default, so run it through
`uv run`:

```bash
# smoke run, a few seconds
uv run benchopt run . --config configs/smoke.yml

# smoke run on real EEG (group eeg), subject 1, a few seconds once cached
uv run benchopt run . --config configs/eeg_smoke.yml

# a selection
uv run benchopt run . -s riemann -s logdet \
    -d "Simulated[n_matrices=20,n_channels=16,scale=[1e-12,1.0]]" -r 3
```

Without selection, `uv run benchopt run .` runs the full default grid
(336 datasets, 14 solver configurations), as `configs/full.yml` does with 3
repetitions: use a cluster. Results are written in `outputs/` (parquet and
HTML). The covariances of real EEG are cached in `$BENCHMARK_MEAN_CACHE`
(default `~/.cache/benchmark_mean`).

## Test

```bash
uvx pre-commit run --all-files  # ruff, commit message, file size
uv run pytest
uv run benchopt test . --skip-install
```

## Use a branch of pyRiemann

pyRiemann comes from its `master` branch, the commit being pinned in
`uv.lock`. To benchmark another branch, for example one adding a `crit`
parameter to the means:

```bash
uv add "pyriemann @ git+https://github.com/pyRiemann/pyRiemann" --branch <branch>
uv run benchopt run . --config configs/smoke.yml -s "logdet[tol=1e-4,crit=<crit>]"
```

With `tol > 0`, the solver runs the stopping rule of pyRiemann as is.
`uv lock --upgrade-package pyriemann` follows new commits of the branch.
