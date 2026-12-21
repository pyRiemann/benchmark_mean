# Benchmark repository for iterative means of positive-definite matrices

`Benchopt` is a package to simplify and make more transparent and reproducible
the comparisons of optimization algorithms.
For positive-definite matrices, some means are closed-form, while others are
iterative, and their convergence properties must be benchmarked.

This repo compares the convergence and the stopping criteria of the iterative
means of [pyRiemann](https://github.com/pyRiemann/pyRiemann) (Riemann, log-det,
Wasserstein, Thompson, power, ALE, ALM, BMP, cheap, masked) across numbers
of matrices, dimensions, conditionings and scale factors, on SPD and PSD
inputs, simulated and real EEG covariances
([pyRiemann#429](https://github.com/pyRiemann/pyRiemann/issues/429)).
Each mean runs once with `tol=0`, its iterates being recorded by the
`callback` argument of a branch of pyRiemann (below), and
[benchopt](https://benchopt.github.io) evaluates several candidate criteria
and the distance to a reference mean at every iteration. See [docs/design.md](docs/design.md).

[docs/convergence-all-iterates.md](docs/convergence-all-iterates.md)
compares stopping criteria on all iterates of `mean_alm`, `mean_bmp` and
`mean_cheap` ([pyRiemann#534](https://github.com/pyRiemann/pyRiemann/pull/534)),
outside benchopt: `uv run python -m reports.convergence_all_iterates`.

## Report

The report *Revisiting the stopping criteria of iterative means*, which
recommends a criterion, a tolerance and a `maxiter` for each mean, is
attached as a PDF to the release
[report-2026-12-21](https://github.com/pyRiemann/benchmark_mean/releases/tag/report-2026-12-21).
Its sources are in [docs/report](docs/report).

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

benchopt evaluates one iterate per run of its sampling: give
`--max-runs 20001`, as the configs do, to evaluate whole trajectories (its
default, 100, stops at the 100th iteration). It prints a progress line per
iterate: filter them out of logs.

Without selection, `uv run benchopt run .` runs the full default grid
(336 datasets, 14 solver configurations), as `configs/full.yml` does with 3
repetitions: use a cluster. Results are written in `outputs/` (parquet and
HTML). The covariances of real EEG are cached in `$BENCHMARK_MEAN_CACHE`
(default `~/.cache/benchmark_mean`).

## Cache

benchopt caches each run in `__cache__/`, keyed on the parameters and on the
file of each solver, dataset and objective. The key ignores
`benchmark_utils/`, where the solvers and the criteria are implemented, and
the installed pyRiemann: after changing either, rerun the solvers with `-f`
(for example `-f riemann -f logdet`), which recomputes them and updates the
cache, delete `__cache__/`, or run in a fresh copy. `--no-cache` is not
enough: it leaves the old results in the cache, and they come back at the
next run without it.

## Test

```bash
uvx pre-commit run --all-files  # ruff, commit message, file size
uv run pytest
uv run benchopt test . --skip-install
```

## Use a branch of pyRiemann

pyRiemann comes from the branch `feature/mean-callback` of the fork
[sylvchev/pyRiemann](https://github.com/sylvchev/pyRiemann), the commit being
pinned in `uv.lock`: `master` of pyRiemann with the fix of the masked means
and a `callback` argument to the iterative means, which records their
iterates (not proposed upstream). To benchmark another branch, which needs
that argument too, for example one adding a `crit` parameter to the means:

```bash
uv add "pyriemann @ git+https://github.com/pyRiemann/pyRiemann" --branch <branch>
uv run benchopt run . --config configs/smoke.yml -s "logdet[tol=1e-4,crit=<crit>]"
```

With `tol > 0`, the solver runs the stopping rule of pyRiemann as is.
`uv lock --upgrade-package pyriemann` follows new commits of the branch.
