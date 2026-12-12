# Design of the benchmark

Step 2 of the plan in [pyRiemann#429](https://github.com/pyRiemann/pyRiemann/issues/429):
compare the convergence and the stopping criteria of the iterative means of
pyRiemann across numbers of matrices, dimensions and scale factors, before
choosing a common criterion (step 3).

## Principle: record trajectories, choose the stopping rule afterwards

Every solver calls the pyRiemann function with `tol=0` and `maxiter=k`,
`k` being chosen by benchopt (`sampling_strategy = "iteration"`, run from
scratch for each `k`). The objective evaluates several candidate criteria on
each iterate `M_k`, together with the true error. For any criterion `c` and
tolerance `tol`, the stopping iteration is the first `k` with `c(M_k) <= tol`,
and its quality is the true error at that `k`. One run thus answers for all
criteria and tolerances; there is no need to sweep `tol`.

With `tol=0`, all these algorithms are scale-equivariant in exact arithmetic
(`M_k(cX) = c M_k(X)`), so the scale factor only shows which criteria are
unit-free and where floating point breaks. When the iteration is also
congruence-equivariant (Riemann, log-det, Thompson, ALM, BMP, cheap), the
conditioning of the data plays the same role. It does change the trajectory
of the Wasserstein mean (orthogonally invariant only), of the power mean
(power-Euclidean initialization) and of the ALE mean (AJD initialization).
The dispersion of the matrices and their dimension drive the convergence
speed.

## Data

`datasets/simulated.py`: `X_i = s C^{1/2} expm(sigma S_i) C^{1/2}`, with `C`
of condition number `cond` (eigenvalues log-spaced around 1, random
eigenvectors), `S_i` a symmetric Gaussian matrix normalized so that the
eigenvalues of `sigma S_i` lie roughly in `[-2 sigma, 2 sigma]`, and `s` the
scale factor (1e-12 mimics EEG covariances in V²). Parameters: `n_matrices`,
`n_channels`, `scale`, `cond`, `sigma`; the seed comes from benchopt
(`--seed`, one draw per repetition). Weights are uniform.

## Criteria (objective)

With `Y_i = M^{-1/2} X_i M^{-1/2}` (whitened matrices) and `M_ref` the same
mean run for many iterations (`ref_maxiter`, default 500), the objective
returns:

| Column | Definition | Unit-free | Used today by |
|:--|:--|:--|:--|
| `dist_ref` | `d_R(M, M_ref)`, true error (monitored by benchopt) | yes | |
| `grad_riemann` | `\|\| mean_i log Y_i \|\|_F`, Riemannian gradient of the Karcher cost | yes | `mean_riemann` |
| `residual` | residual of the mean's own fixed-point equation in whitened coordinates (below) | yes | |
| `cost_excess` | `F(M) / F(M_ref) - 1`, `F` = mean squared distance of the mean's own metric | yes | |
| `abs_update` | `\|\| M_k - M_{k-1} \|\|_F` | no | `mean_logdet`, `mean_thompson` |
| `rel_update` | `\|\| M_k - M_{k-1} \|\|_F / \|\| M_{k-1} \|\|_F` (`_compute_crit(Mnew - M, M)` of #429) | yes | `mean_alm`, `mean_bmp`, `mean_cheap` (spectral norm, on an internal iterate) |
| `dist_update` | `d_R(M_k, M_{k-1})`, affine-invariant step length | yes | |

Fixed-point residuals (`residual`), all zero at the solution:

- Riemann: `mean_i log Y_i` (same as `grad_riemann`);
- log-det: `2 mean_i (I + Y_i)^{-1} - I` (twice the Riemannian gradient of
  the S-divergence cost);
- power mean of order `p`: `mean_i Y_i^p - I` (criterion of `mean_power` up
  to a factor `sqrt(n)`);
- Wasserstein: `mean_i T_i - I`, `T_i = M^{-1/2} (M^{1/2} X_i M^{1/2})^{1/2}
  M^{-1/2}` being the optimal transport map from `M` to `X_i`. It is
  unit-free, whereas `mean_wasserstein` stops on
  `J = (mean_i T_i - I) M + M (mean_i T_i - I)`, which scales with `M`;
- Thompson, ALM, BMP, cheap, ALE: no such equation, NaN.

`cost_excess` is defined for Riemann, log-det, Wasserstein and Thompson
(NaN otherwise). For Thompson, the inductive mean is not known to minimize
the sum of squared Thompson distances: the column is informative only.

The update criteria need `M_{k-1}`: `get_result` recomputes it outside the
timed `run`, which doubles the compute but not the reported time.

## Solvers

One file per mean in `solvers/`, the file name being the key of
`pyriemann.geometry.mean.mean_functions`. They share
`benchmark_utils/solver.py`: run the mean with `maxiter=k`, silence the
"Convergence not reached" warning, compute `M_ref` once in `set_objective`.

- `riemann`, `logdet`, `wasserstein`, `thompson`, `ale`, `cheap`;
- `power` with `p` in {-0.5, 0.5} (`p = 0` is `mean_riemann`);
- `alm` runs only for `n_matrices <= 4`: it forwards `tol` and `maxiter` to its
  recursion, so with `tol=0` the cost grows as `k^(n_matrices - 2)`; its
  reference uses its defaults (`tol=1e-14`, `maxiter=100`);
- `bmp` runs only for `n_matrices <= 6` (factorial cost of the recursion).

`dist_ref` only measures the error if the reference is converged: for the
sublinear Thompson inductive mean (step `1/(k+1)`), it underestimates the
error when `k` approaches `ref_maxiter`.

## Pointing at the branch of step 1

Step 1 adds `_compute_crit` and a `crit` parameter to the means. The solvers
have two parameters, `tol` (default 0) and `crit` (default `None`, not
passed to pyRiemann), so the actual stopping rule of a branch can be run as
is, for example `-s "logdet[tol=1e-4,crit=rel]"`. To use the branch:

```bash
uv add "pyriemann @ git+https://github.com/pyRiemann/pyRiemann" --branch <branch>
```

(the commit is pinned in `uv.lock`; `uv lock --upgrade-package pyriemann`
follows the branch).

## Not covered yet

- `maskedmean_riemann` (and `nanmean_riemann`): on real EEG covariances
  (76 electrodes, 1776 matrices), its iterate loses positive definiteness at
  iteration 3 (minimal eigenvalue 2.7e-2, then 2.1e-7, then -2.5e-16): the
  step rule (`nu` multiplied by 0.95 or 0.5 after the step, without line
  search) does not bound the step. It needs a dataset with masks or NaN, a
  real-data dataset, and a criterion on the minimal eigenvalue of `M`.
- Fixed-rank Wasserstein mean (`rank`), PSD inputs, sample weights, HPD
  matrices, PyTorch backend.
