# Design of the benchmark

Step 2 of the plan in [pyRiemann#429](https://github.com/pyRiemann/pyRiemann/issues/429):
compare the convergence and the stopping criteria of the iterative means of
pyRiemann across numbers of matrices, dimensions and scale factors, before
choosing a common criterion (step 3).

## Principle: record trajectories, choose the stopping rule afterwards

Every solver runs the pyRiemann function once, with `tol=0` and
`maxiter=ref_maxiter` (500, 20000 for the masked means), and records every
iterate with the `callback` argument of the means (branch
`feature/mean-callback` of the fork sylvchev/pyRiemann, not proposed
upstream): the iterate `M_k` is the mean returned with `maxiter=k`, and a run
that returns early ends with its last iterate repeated, as the mean returns
it for any larger `maxiter`. benchopt then evaluates every iterate
(`sampling_strategy = "callback"`, `get_next(k) = k + 1`), up to the
reference. The objective evaluates several candidate criteria on each
iterate `M_k`, together with the true error. For any criterion `c` and
tolerance `tol`, the stopping iteration is the first `k` with `c(M_k) <= tol`,
and its quality is the true error at that `k`. One run thus answers for all
criteria and tolerances; there is no need to sweep `tol`.

The criteria are computed on the symmetric parts of the iterates: the means
that invert with `solve` (log-det, power with `p > 0`, Wasserstein) return
slightly non-symmetric matrices, and `distance_riemann` reads one triangle
of them. `asym`, `|| M - (M + M^T) / 2 ||_F / || M ||_F`, records the part
removed.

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
`n_channels`, `scale`, `cond`, `sigma`, `kernel`; the seed comes from
benchopt (`--seed`, one draw per repetition). Weights are uniform.

`kernel` makes PSD inputs, `X_i <- P_i X_i P_i` with `P_i` an orthogonal
projector:

- `none`: SPD inputs;
- `common`: `P = I - 1 1^T / n`, the average reference: rank `n - 1`, kernel
  spanned by the vector of ones, shared by all matrices (EEG covariances
  with common average reference);
- `independent`: `P_i` projects on a random subspace of dimension `n // 2`,
  one per matrix (covariances estimated from `n / 2` samples). With few
  matrices, their Wasserstein barycenter is itself singular.

`datasets/bnci.py`: covariance matrices of the 576 epochs per subject of
BNCI2014_001 (22 EEG electrodes, motor imagery paradigm of MOABB: 8-32 Hz,
4 s), in the units of MOABB (eigenvalues from about 1e-2 to 1e3).
Parameters: `subject` (1 to 9), `estimator` (`scm`, `oas`, `lwf`), `car`
(common average reference of the epochs: SCM covariances of rank `n - 1`
with a common kernel; the shrinkage of `oas` and `lwf` makes them SPD), and
`n_matrices` (random subset, seeded by the repetition). MOABB is in the
dependency group `eeg` (`uv sync --group eeg`): without it, benchopt sees
the dataset as not installed and skips it. The data are read from
`MNE_DATA` (`MOABB_DOWNLOAD_PROVIDER=upstream`, set by default, reads the
local copies instead of downloading them from NEMAR), and the covariances
are cached in `$BENCHMARK_MEAN_CACHE` (default `~/.cache/benchmark_mean`,
outside the repository): loading a subject takes about 1 s, 3 ms once
cached.

`datasets/masked.py`: semi-synthetic masks on real covariances, mimicking
datasets recorded with different montages. The matrices are split into
`n_groups` pseudo-datasets; each one observes a window of `keep * n`
consecutive electrodes of a random permutation, the windows starting every
`n / n_groups` electrodes, so that every electrode is observed. With
`n = 22` and 4 groups, `keep = 0.8` makes every pair of electrodes
co-observed, `keep = 0.5` leaves 61 pairs never co-observed: the masked
mean is then not unique, and the NaN-mean initializing `nanmean_riemann`
has NaN entries. The full matrices and the masks are given to the
objective. `source="simulated"` uses `make_matrices` of size 8 instead of
BNCI2014_001, for the tests and the smoke run without MOABB.

Beyond EEG, to vary the dispersion, the conditioning and the scale of the
data (all SPD, `kernel = "none"`; `n_matrices` in {20, 100, 200}, a random
subset seeded by the repetition; helpers in `benchmark_utils/real.py`):

- `datasets/gaussian.py` (RiemannianGaussian): `make_gaussian_blobs` of
  pyRiemann, two Riemannian Gaussian clouds of dispersion `class_disp`
  (0.25, 1) whose centers are `class_sep` apart (0: one cloud; 2; 4), in
  dimension 4 or 8 (the slice sampling of the eigenvalues is slow beyond);
  a fraction `outlier_fraction` (0, 0.05, 0.2) of the matrices is
  replaced by `make_outliers` around the first center (`outlier_coeff =
  10`).
- `datasets/tep.py`: Tennessee Eastman process, simulations of Rieth et
  al. (2017, Harvard Dataverse doi:10.7910/DVN/6C3JR1), 52 variables in
  their own units; SCM of 420 training runs of 500 samples, fault-free
  (`faults="none"`) or runs 1 to 20 of the fault-free process and of each
  of the 20 faults (`"all"`). The data are on Margaret (`$TEP_DIR`);
  elsewhere the dataset is not installed and skipped.
- `datasets/breizhcrops.py`: the 122,601 covariances (13 x 13, OAS of
  Sentinel-2 bands) of BreizhCrops distributed with the code of de Surrel
  et al. (ICML 2025), downloaded from a pinned commit of their repository
  (it has no licence file), cast to float64.
- `datasets/salinas.py`: Salinas hyperspectral image (204 bands), PCA to
  `n_components` (5, 16), SCM of the 81 pixels of 1344 non-overlapping
  9 x 9 windows.
- `datasets/natops.py`: UEA NATOPS (motion capture, 24 dimensions), one
  covariance per series of 51 samples (360 series, train and test),
  `estimator` `scm` or `oas`.

Downloads use the standard library, into `$BENCHMARK_MEAN_CACHE/downloads`;
Margaret compute nodes may lack internet, so the caches are built on the
login node first. Descriptors of the cached sets (200 matrices for the
dispersion, median distance to their Riemannian mean):

| set | n | K | median condition number | trace | median d_R to the mean |
|---|---|---|---|---|---|
| TEP, none | 52 | 420 | 2.2e10 | 2.3e3 to 3.9e3 | 3.1 |
| TEP, all | 52 | 420 | 2.9e10 | 2.5e3 to 1.6e5 | 7.1 |
| BreizhCrops | 13 | 122,601 | 2.3e2 | 0.19 to 1.0 | 0.83 |
| Salinas, 5 | 5 | 1344 | 1.5e3 | 9.8e3 to 1.4e8 | 5.2 |
| Salinas, 16 | 16 | 1344 | 2.8e4 | 1.8e4 to 1.4e8 | 6.8 |
| NATOPS, scm | 24 | 360 | 9.4e5 | 2.1 to 15 | 14.7 |
| NATOPS, oas | 24 | 360 | 4.4e2 | 2.1 to 15 | 5.9 |

`mean_riemann` with its defaults does not converge on TEP (all) and
NATOPS (scm).

## Criteria (objective)

With `Y_i = M^{-1/2} X_i M^{-1/2}` (whitened matrices) and `M_ref` the same
mean run for many iterations (`ref_maxiter`, default 500), the objective
returns:

| Column | Definition | Unit-free | Used today by |
|:--|:--|:--|:--|
| `dist_ref` | true error: `d_R(M, M_ref)` on SPD inputs, `d_BW(M, M_ref) / d_BW(M_ref, 0)` on PSD inputs | yes | |
| `grad_riemann` | `\|\| mean_i log Y_i \|\|_F`, Riemannian gradient of the Karcher cost | yes | `mean_riemann` |
| `grad_bw` | `\|\| Y - mean_i X_i^{1/2} Q_i \|\|_F / \|\| Y \|\|_F`, relative Bures-Wasserstein gradient of the Wasserstein cost (below) | yes | `mean_wasserstein(rank=r)`, not relative |
| `residual` | residual of the mean's own fixed-point equation in whitened coordinates (below) | yes | |
| `cost_excess` | `F(M) / F(M_ref) - 1`, `F` = mean squared distance of the mean's own metric | yes | |
| `abs_update` | `\|\| M_k - M_{k-1} \|\|_F` | no | `mean_logdet`, `mean_thompson` |
| `rel_update` | `\|\| M_k - M_{k-1} \|\|_F / \|\| M_{k-1} \|\|_F` (`_compute_crit(Mnew - M, M)` of #429) | yes | |
| `dist_update` | step length, `d_R(M_k, M_{k-1})` on SPD inputs, `d_BW(M_k, M_{k-1}) / d_BW(M_{k-1}, 0)` on PSD inputs | yes | |
| `first_update` | `\|\| M_0^k - M_0^{k-1} \|\|_2 / \|\| M_0^{k-1} \|\|_2`, on the iterates below | yes | `mean_alm`, `mean_bmp`, `mean_cheap` (pyRiemann master) |
| `spread_iteration` | `max_i \|\| M_i^k - M_k \|\|_2 / \|\| M_k \|\|_2`, spread of the iterates around their mean (fph) | yes | `mean_alm`, `mean_bmp`, `mean_cheap` (pyRiemann#534) |
| `spread_progression_max`, `spread_progression_mean` | max and mean over `i` of `\|\| M_i^k - M_i^{k-1} \|\|_2 / \|\| M_i^{k-1} \|\|_2`, progression of each iterate (qbarthelemy) | yes | |
| `min_eig` | `lambda_min(M) / lambda_max(M)`, loss of positive definiteness | yes | |
| `ref_iter` | iterations of `M_ref`, below `ref_maxiter` after a breakdown | | |
| `monitor` | `dist_ref`, 0 after a breakdown (monitored by benchopt) | | |

Fixed-point residuals (`residual`), all zero at the solution:

- Riemann: `mean_i log Y_i` (same as `grad_riemann`);
- log-det: `2 mean_i (I + Y_i)^{-1} - I` (twice the Riemannian gradient of
  the S-divergence cost);
- power mean of order `p`: `mean_i Y_i^p - I` (criterion of `mean_power` up
  to a factor `sqrt(n)`);
- Wasserstein: `mean_i T_i - I`, `T_i = M^{-1/2} (M^{1/2} X_i M^{1/2})^{1/2}
  M^{-1/2}` being the optimal transport map from `M` to `X_i`. It is
  unit-free, whereas `mean_wasserstein` stops on
  `J = (mean_i T_i - I) M + M (mean_i T_i - I)`, which scales with `M`.
  On PSD inputs, and for the fixed-rank mean, it is `grad_bw`;
- Thompson, ALM, BMP, cheap, ALE: no such equation, NaN.

`cost_excess` is defined for Riemann, log-det, Wasserstein and Thompson
(NaN otherwise). For Thompson, the inductive mean is not known to minimize
the sum of squared Thompson distances: the column is informative only.

The update criteria need `M_{k-1}`: `get_result` recomputes it outside the
timed `run`, which doubles the compute but not the reported time.

### PSD inputs

Every criterion that whitens by `M^{-1/2}` or takes the logarithm of `X_i`
is undefined on PSD inputs and is NaN there: `grad_riemann`, the whitened
residuals, `cost_excess` of the affine-invariant, log-det and Thompson
metrics, and the affine-invariant distances. The PSD criteria come from the
Bures-Wasserstein (BW) geometry, the only one of pyRiemann's iterative means
defined on PSD matrices. `d_BW(cA, cB) = sqrt(c) d_BW(A, B)`, so the BW
distances are divided by `d_BW(M_ref, 0) = sqrt(tr M_ref)` to be unit-free;
`cost_excess` and `rel_update` are ratios, hence unit-free; `abs_update`
is not. `min_eig` is a ratio of eigenvalues, about 0 on PSD inputs. Unlike
`d_R`, `d_BW` is orthogonally invariant only: the conditioning `cond`
changes the PSD criteria.

`grad_bw` follows the quotient geometry of fixed-rank PSD matrices
(Massart and Absil, SIMAX 2020), used by `mean_wasserstein(rank=r)`. With
`M = Y Y^T`, `Y` of size `n x r`, the cost is
`f(Y) = mean_i d_BW^2(Y Y^T, X_i) / 2 = mean_i min_Q || Y - X_i^{1/2} Q ||_F^2 / 2`,
its gradient is `Y - mean_i X_i^{1/2} Q_i`, `Q_i` (`n x r`) being the polar
factor of `X_i^{1/2} Y`, and the mean iterates `Y <- Y - grad f(Y)`: it stops
on `|| grad f(Y) ||_F`, which scales as `sqrt(c)`. `grad_bw` divides it by
`|| Y ||_F = d_BW(M, 0)`. For SPD `M` and `r = n`,
`grad f(Y) = (I - mean_i T_i) M^{1/2}` up to a rotation, whose squared norm
`tr((I - mean_i T_i) M (I - mean_i T_i))` is the squared BW norm of the
Riemannian gradient: `grad_bw` is the BW analogue of `grad_riemann`. It is
computed for every mean, with `r = n` but for the fixed-rank mean.

Precision: the trace formula of `d_BW` (`distance_wasserstein`) loses half
the digits, its floor being about `sqrt(eps) = 1e-8` relative. The BW
distances of the criteria are Procrustes distances between factors,
`min_Q || Y_A - Y_B Q ||_F`, accurate to about `1e-15` when the factors have
the rank of the matrices. Factors of rank `n` of a singular matrix contain
square roots of rounding errors, so the floor is again about `1e-8`: for
`rank="full"` on PSD inputs, and for `cost_excess` (trace formula).

### Masked means

With masks `U_i` (`n x n_i`, semi-orthogonal), `M_i = U_i^T M U_i` and
`L_i = log(M_i^{-1/2} U_i^T X_i U_i M_i^{-1/2})`:

- `residual` is the whitened direction of `maskedmean_riemann`,
  `|| M^{-1/2} J M^{-1/2} ||_F` with `J = mean_i U_i M_i^{1/2} L_i M_i^{1/2}
  U_i^T` (pyRiemann stops on `|| J ||_F`, which scales with `M`);
- `grad_riemann` is the whitened Riemannian gradient of the masked cost
  `mean_i d_R^2(U_i^T M U_i, U_i^T X_i U_i) / 2`, that is
  `|| M^{1/2} (mean_i U_i M_i^{-1/2} L_i M_i^{-1/2} U_i^T) M^{1/2} ||_F`;
- `cost_excess` uses the masked cost.

Both directions are equal for masks of rank `n`, not otherwise: `J` is not
the gradient of the masked cost that the docstring says is minimized. On
`make_matrices(6, 4)` with masks of 3 electrodes out of 4, the fixed point
of `J` (`|| J || = 3e-15`) has a gradient of 3.8e-3 and a masked cost
2e-4 higher (relative) than the minimizer found by a Riemannian gradient
descent. Besides, `nu` decreases at every iteration (`x 0.95` at best), so
the total step is bounded and the iterate can stall before the fixed point
of `J` (8e-6 there).

### Breakdown

A mean breaks down when pyRiemann raises on a matrix that is not positive
definite (`ValueError` or `LinAlgError`), when it returns a non-finite
matrix, or, on SPD inputs, a matrix that is not numerically positive
definite (`lambda_min <= n eps lambda_max`). The trajectory ends at the
first iterate that breaks down (NaN when pyRiemann raises), whose criteria
are NaN but `min_eig` and `asym`. benchopt drops a run whose monitored value
is NaN (status "diverged"), so the objective monitors `monitor`, which is 0
after a breakdown. `M_ref` is then the last valid iterate
(`ref_iter < ref_maxiter`), and `dist_ref` is a distance to that iterate,
not an error.

## Solvers

One file per mean in `solvers/`, the file name being the key of
`pyriemann.geometry.mean.mean_functions` (attribute `mean` otherwise).
They share `benchmark_utils/solver.py`: record the iterates of one run in
`set_objective`, its last valid iterate being `M_ref`, replay them in `run`,
silence the "Convergence not reached" warning, and skip the datasets whose `kernel` is not in their
attribute `kernels` (only `none` by default: SPD inputs).

- `riemann`, `logdet`, `wasserstein`, `thompson`, `ale`, `cheap`;
- `power` with `p` in {-0.5, 0.5} (`p = 0` is `mean_riemann`);
- `alm` runs only for `n_matrices <= 4`: it forwards `tol` and `maxiter` to its
  recursion, so with `tol=0` the cost grows as `k^(n_matrices - 2)`; its run
  uses its defaults (`tol=1e-14`, `maxiter=100`), so that its inner means
  are accurate to `1e-14`, and its trajectory ends where it stops;
- `bmp` runs only for `n_matrices <= 6` (factorial cost of the recursion);
- `alm`, `bmp` and `cheap` iterate on one matrix per input, `M_i^k`, and
  return their arithmetic mean `M_k`: their callback also gets these
  iterates (branch `feature/mean-callback` of the fork), from which the
  solver computes `first_update` and the spread criteria at each iterate,
  keeping only the last iterates (`K` matrices). `bmp` and `cheap` run 50
  iterations, their default `maxiter`: they converge within 25, after which
  rounding moves the mean of the iterates steadily, as equal iterates are
  all fixed points (`2 10^-9` in 500 iterations for `bmp` on Simulated, 16
  channels, condition number `10^6`), which would shift `M_ref`;
- `wasserstein` (inductive, full rank) needs `M^{-1/2}`: it skips common
  kernels, whose mean is singular from its initialization (the arithmetic
  mean), and breaks down on independent kernels when the barycenter is
  singular;
- `wasserstein_rank`: `mean_wasserstein(rank=r)` with `rank` in {`full`,
  `data`}, `full` being `n` and `data` the largest numerical rank of the
  `X_i` (`n - 1` for common kernels, `n // 2` for independent ones; skipped
  on SPD inputs). It runs on all kernels.

- `maskedmean_riemann`, `nanmean_riemann`: run only on masked data (dataset
  attribute `masked`), with the masks, or with NaN outside the observed
  electrodes. Their initializations differ: the identity for
  `maskedmean_riemann`, the entrywise NaN-mean plus `1e-6 I` for
  `nanmean_riemann`.

No solver for the arithmetic mean: it is the iterate `k = 0` of the
Wasserstein means.

`dist_ref` only measures the error if the reference is converged: for the
sublinear Thompson inductive mean (step `1/(k+1)`), it underestimates the
error when `k` approaches `ref_maxiter`.

## First results (smoke runs, not the full grid)

- `maskedmean_riemann` loses positive definiteness on masked BNCI2014_001
  covariances (subject 1, 100 or 576 matrices, 4 groups), as on the real
  cross-dataset EEG: minimal eigenvalue 1 (identity), then 0.39, 0.14,
  8e-10, 6e-16 (`keep = 0.5`); 1, 0.17, 0.083, 1e-16, -2.7e-7
  (`keep = 0.75`); 1, 0.065, 9e-9, -1.9e-15 (`keep = 0.8`, every pair
  co-observed). The same at iteration 3 for subjects 2 and 3, with data
  divided by their mean variance, or initialized at the mean variance times
  the identity; with masks of rank `n` (Riemannian mean), the iterate stays
  well-conditioned. The whitened direction grows along the iterations
  (4.9, 3.4, 40, 1e10 for `keep = 0.5`): the step `nu J` is not controlled.
- `nanmean_riemann` breaks down at its initialization on the same data: the
  entrywise NaN-mean of covariances observed on different electrodes is not
  positive definite (minimal eigenvalue -0.97 with `keep = 0.8`), and has
  NaN entries when some pairs are never co-observed.
- The inductive Wasserstein mean breaks down on PSD inputs with independent
  kernels when their barycenter is singular (e.g., 4 matrices of rank 1 in
  dimension 3, iteration 17 or 31 depending on the scale), whereas
  `wasserstein_rank` (`rank="full"`) converges to it.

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

`configs/crit.yml` compares `crit="absolute"` and `crit="relative"` at
`tol=1e-6` on the same matrices scaled by 1e-12, 1 and 1e6. First run
(2026-12-12, branch `feature/mean-convergence-criterion` of the sylvchev fork,
20 SPD matrices 8 x 8, condition number 100), `dist_ref` where the mean stops:

| mean | crit | scale 1e-12 | scale 1 | scale 1e6 |
|---|---|---|---|---|
| logdet | absolute | 1.1e+00 | 2.6e-07 | 2.4e-13 |
| logdet | relative | 3.1e-06 | 3.1e-06 | 3.1e-06 |
| thompson | absolute | 1.8e-01 | 1.4e-04 | 3.7e-04 |
| thompson | relative | 3.8e-04 | 3.8e-04 | 3.8e-04 |
| wasserstein | absolute | 4.0e-02 | 1.6e-08 | 3.7e-12 |
| wasserstein | relative | 1.7e-06 | 1.7e-06 | 1.7e-06 |

With the absolute criterion the mean stops at once at scale 1e-12 and runs
longer than needed at scale 1e6; with the relative one the error does not
depend on the units. The Thompson errors at 1e-4 reflect its sublinear
convergence, and the reference itself (500 iterations) is not exact there.

## Not covered yet

- Sample weights, HPD matrices, PyTorch backend.
- The real cross-dataset EEG (76 electrodes, 1776 matrices) where the
  breakdown of `maskedmean_riemann` was first seen.
