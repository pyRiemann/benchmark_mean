# benchmark_mean

Benchopt benchmark for mean of positive-definite matrices.

It compares the convergence and the stopping criteria of the iterative means
of [pyRiemann](https://github.com/pyRiemann/pyRiemann) (Riemann, log-det,
Wasserstein, Thompson, power, ALE, ALM, BMP, cheap) across numbers of
matrices, dimensions, conditionings and scale factors
([pyRiemann#429](https://github.com/pyRiemann/pyRiemann/issues/429)).
Each mean runs with `tol=0` for a number of iterations chosen by
[benchopt](https://benchopt.github.io), and the objective records several
candidate criteria and the distance to a reference mean along the
iterations. See [docs/design.md](docs/design.md).

## Install

Dependencies are managed by [uv](https://docs.astral.sh/uv/)
(`pyproject.toml`, `uv.lock`); `benchopt install` and its conda
environments are not needed.

```bash
git clone https://github.com/pyRiemann/benchmark_mean
cd benchmark_mean
uv sync
```

## Run

`benchopt run` uses the current environment by default, so run it through
`uv run`:

```bash
# smoke run, a few seconds
uv run benchopt run . --config configs/smoke.yml

# a selection
uv run benchopt run . -s riemann -s logdet \
    -d "Simulated[n_matrices=20,n_channels=16,scale=[1e-12,1.0]]" -r 3
```

Without selection, `uv run benchopt run .` runs the full default grid
(162 datasets, 12 solver configurations): use a cluster. Results are written
in `outputs/` (parquet and HTML).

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
