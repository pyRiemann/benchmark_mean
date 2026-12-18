# Convergence of all iterates of mean_alm, mean_bmp and mean_cheap

Question of pyRiemann#534: these means iterate on one matrix per input,
$M_i^k$, and return their arithmetic mean $\bar M^k$. The stopping criterion
of pyRiemann master is the relative displacement of $M_0$ only. Which
criterion guarantees that the returned mean is within `tol` of its limit?

- **first**: $\|M_0^k - M_0^{k-1}\|_2 / \|M_0^{k-1}\|_2$, pyRiemann master;
- **spread_progression_max** and **spread_progression_mean**: the largest and
  the mean over $i$ of $\|M_i^k - M_i^{k-1}\|_2 / \|M_i^{k-1}\|_2$, the
  progression of each iterate between two iterations, suggested by
  qbarthelemy in the review of pyRiemann#534 (the largest is the first
  version of pyRiemann#534);
- **mean**: $\|\bar M^k - \bar M^{k-1}\|_2 / \|\bar M^{k-1}\|_2$, the
  displacement of what the functions return;
- **spread_iteration**: $\max_i \|M_i^k - \bar M^k\|_2 / \|\bar M^k\|_2$, the
  spread of the iterates around what the functions return, at one iteration,
  suggested by fph in the review and adopted by pyRiemann#534;
- **spread_iteration_fro**: the same in Frobenius norm,
  $\max_i \|M_i^k - \bar M^k\|_F / \|\bar M^k\|_F$, cheaper to compute, asked
  for by qbarthelemy in the review of pyRiemann#534.

## Method

`benchmark_utils/all_iterates.py` reproduces the outer loops of pyRiemann
master one step at a time, with the same calls to pyRiemann inside a step
(`tests/test_all_iterates.py`: same means as pyRiemann to $10^{-12}$). Each case
runs 150 (ALM), 12 (BMP) or 25 (cheap) iterations; the last returned mean is
the limit $M^*$. At each iteration we record the six criteria and the
**error** $\|\bar M^k - M^*\|_2 / \|M^*\|_2$ (and the same in Frobenius
norm), then read where pyRiemann's loop would stop for each criterion and
tolerance. The inner means are those of the
pyRiemann of the project environment, which stop on **first**.

Cases (240): simulated SPD matrices $C^{1/2} \exp(S_i) C^{1/2}$ as in the
`Simulated` dataset (4 and 16 channels, condition numbers $10^2$ and $10^6$, 2
seeds), 3 and 4 matrices for ALM, 3 to 5 for BMP, 4 to 100 for cheap; and the
first epochs of BNCI2014_001 (subjects 1 to 3 with SCM, subject 1 with OAS
after common average reference). BMP and cheap also run with random weights,
and with random weights whose first one is zero. One ALM case (4 matrices,
condition number $10^6$) is left out of the tables: its spread oscillates
between $3 \cdot 10^{-12}$ and $2 \cdot 10^{-11}$ from iteration 30 on, above
the $10^{-11}$ threshold used to accept $M^*$.

Script: `uv run python -m reports.convergence_all_iterates` (2 minutes on a
laptop). Tables: [convergence/tables.md](convergence/tables.md); per-case
stops: `outputs/convergence/stops.csv`.

![Criteria, spread and error along the iterations](convergence/curves.png)

## Results

1. **The criterion of master fails for BMP with a zero first weight.** After
   one step, $M_0$ is the BMP mean of the other matrices and no longer moves:
   the criterion falls to $10^{-12}$ at iteration 2 while the other iterates
   still move (figure, middle). At `tol=1e-8` the returned mean is off by
   $2.5 \cdot 10^{-7}$, 25 times the tolerance. Without zero weights it is
   correct (errors at most $0.5$ `tol` for `tol` from $10^{-2}$ to
   $10^{-10}$).
2. **spread_progression_max and spread_progression_mean are the most
   conservative.** Worst error over cases at `tol=1e-8`:
   $3.7 \cdot 10^{-3}$ and $3.2 \cdot 10^{-3}$ (ALM), $6.9 \cdot 10^{-4}$
   (BMP) and $1.3 \cdot 10^{-3}$ (cheap) times `tol`, for the max and the
   mean; at most $0.50$ `tol` (ALM), $0.069$ `tol` (BMP) and $0.13$ `tol`
   (cheap) for `tol` from $10^{-2}$ to $10^{-10}$. They also bound the spread
   of the iterates ($\le 0.33$ `tol` for the max, $\le 0.48$ `tol` for the
   mean, down to $10^{-10}$), so the iterates agree when they stop. Their
   median number of iterations is that of master or one more for BMP and
   cheap, up to two more for ALM; the mean saves one iteration over the max
   in some cases.
3. **mean (the returned mean) also guarantees the result, and halves the cost
   of ALM.** Worst error at `tol` from $10^{-2}$ to $10^{-10}$: $0.32$ `tol`
   (ALM); at `tol=1e-8`, $7.8 \cdot 10^{-4}$ `tol` (BMP) and
   $1.3 \cdot 10^{-3}$ `tol` (cheap). For ALM, the mean of the iterates
   converges about twice as fast as the iterates (figure, left): their
   deviations from the limit nearly cancel in the mean. The median number of
   ALM iterations at `tol=1e-8` goes from 26 to 13. The iterates may still
   disagree when it stops (ALM spread up to $6.7 \cdot 10^{3}$ `tol` at
   `tol=1e-8`), which does not affect the returned mean. For BMP and cheap, it
   saves one iteration at most, in median.
4. **spread_iteration (#534) guarantees both the returned mean and the
   agreement of the iterates, with the fewest iterations for BMP and
   cheap.** Worst error at `tol` from $10^{-2}$ to $10^{-10}$: $0.50$ `tol`
   (ALM), $0.14$ `tol` (BMP) and $0.28$ `tol` (cheap); with a zero first
   weight, BMP stops within $0.035$ `tol` at `tol=1e-8`. By construction, the
   iterates agree to `tol` when it stops. Its median number of iterations is
   at most that of master. Over the 1195 stops at `tol` from $10^{-2}$ to
   $10^{-10}$, it stops one iteration before spread_progression_max in 95 %
   of them and two before in 4 %, and one before spread_progression_mean in
   94 % of them; for BMP and cheap it is the smallest of the five criteria,
   while mean needs half as many for ALM. With the inner means of the branch
   of pyRiemann#534, which stop on the spread too (`PYTHONPATH` pointing to a
   checkout of that branch), the worst ALM error at `tol=1e-10` is $0.75$
   `tol`, the value quoted in the review; the conclusions do not change.
5. **When the spread is small and the progression large, the mean has
   already converged.** The progression criteria measure the last step,
   which is still large at the iteration where the iterates come together
   (figure, middle and right): this is the iteration that spread_iteration
   saves. Equal iterates are a fixed point of the three iterations, as the
   mean of equal matrices is that matrix, so the iterates move little once
   their spread is small. In the 239 cases, the error at the stop of
   spread_iteration exceeds its spread only at the rounding floor (errors
   below $5 \cdot 10^{-11}$), and it stays below $0.50$ `tol`: no case
   stops early because the iterates agree while their mean still moves.
6. **Below about $10^{-11}$, no criterion can guarantee `tol`.** At `tol=1e-12`
   and `1e-14`, the progression criteria, mean and spread_iteration return
   errors of 1.6 to 50 times `tol` (rounding, condition number $10^6$), and
   in 18 to 54 % of the cases the criterion never falls below $10^{-14}$
   within the run, so that pyRiemann would stop at `maxiter` with a warning.
   This concerns the default `tol=1e-14` of `mean_alm`.
7. **In Frobenius norm, spread_iteration stops at the same iteration.** As
   $\|A\|_2 \le \|A\|_F \le \sqrt{n}\, \|A\|_2$ for $n \times n$ matrices, the
   two relative spreads differ at most by a factor $\sqrt{n}$ either way;
   in these cases, this seldom moves the stop. Over the 1195 stops at `tol` from $10^{-2}$ to $10^{-10}$,
   spread_iteration_fro stops at the same iteration as spread_iteration in
   1184, one iteration earlier in 7 and one later in 4. The worst errors are
   unchanged: $0.50$ `tol` (ALM), $0.14$ `tol` (BMP) and $0.28$ `tol` (cheap)
   in spectral norm, $0.50$, $0.15$ and $0.31$ `tol` in Frobenius norm; with
   a zero first weight, BMP still stops within $0.035$ `tol` at `tol=1e-8`.
   The iterates then agree to `tol` in Frobenius norm, and to $1.2$ `tol` in
   spectral norm. On a laptop (`uv run python -m reports.spread_norm_cost`,
   Apple M5 Pro), the spread costs 0.05 % of an iteration of ALM and BMP in
   spectral norm, 0.5 to 0.6 % of an iteration of cheap with 100 matrices,
   and 9.5 % with 4 matrices, whose iteration takes 0.4 ms; the Frobenius
   norm divides these costs by 10 to 40.

## Outcome for pyRiemann#534

- pyRiemann#534 adopts **spread_iteration**, suggested by fph: it fixes the
  failure of master with a zero weight, guarantees by construction that the
  iterates agree when it stops, and stops one iteration before the
  progression criteria.
- **spread_progression_max** and **spread_progression_mean**, suggested by
  qbarthelemy, also fix the failure, return the mean within $0.5$ `tol` of
  its limit and bound the spread of the iterates. They wait for the iterates
  to stop moving, one more iteration, that is $K$ more inner means.
- **mean** would halve the iterations of ALM, but lets the iterates disagree
  when it stops.
- **spread_iteration_fro**, asked for by qbarthelemy, stops at the same
  iteration as spread_iteration in 99 % of the cases, never more than one
  iteration apart, with the same worst errors, and costs 10 to 40 times
  less; the spectral norm costs less than 1 % of an iteration, except for
  cheap on a few matrices (9.5 % with 4). pyRiemann#534 now computes the
  spread in Frobenius norm.
- The default `tol=1e-14` of `mean_alm` is below the attainable accuracy of
  ill-conditioned inputs; `1e-10` to `1e-12` would avoid spurious warnings.
