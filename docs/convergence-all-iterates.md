# Convergence of all iterates of mean_alm, mean_bmp and mean_cheap

Question of pyRiemann#534: these means iterate on one matrix per input,
$M_i^k$, and return their arithmetic mean $\bar M^k$. The stopping criterion
of pyRiemann master is the relative displacement of $M_0$ only. Which
criterion guarantees that the returned mean is within `tol` of its limit?

- **first**: $\|M_0^k - M_0^{k-1}\|_2 / \|M_0^{k-1}\|_2$, pyRiemann master;
- **max**: $\max_i \|M_i^k - M_i^{k-1}\|_2 / \|M_i^{k-1}\|_2$, the first
  version of pyRiemann#534;
- **mean**: $\|\bar M^k - \bar M^{k-1}\|_2 / \|\bar M^{k-1}\|_2$, the
  displacement of what the functions return;
- **spread**: $\max_i \|M_i^k - \bar M^k\|_2 / \|\bar M^k\|_2$, the distance
  of the iterates to what the functions return, suggested by fph in the
  review and adopted by pyRiemann#534.

## Method

`benchmark_utils/all_iterates.py` reproduces the outer loops of pyRiemann
master one step at a time, with the same calls to pyRiemann inside a step
(`tests/test_all_iterates.py`: same means as pyRiemann to $10^{-12}$). Each case
runs 150 (ALM), 12 (BMP) or 25 (cheap) iterations; the last returned mean is
the limit $M^*$. At each iteration we record the four criteria and the
**error** $\|\bar M^k - M^*\|_2 / \|M^*\|_2$, then read where pyRiemann's loop
would stop for each criterion and tolerance. The inner means are those of the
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
2. **max (first version of #534) is the most conservative.** Worst error over cases at
   `tol=1e-8`: $3.7 \cdot 10^{-3}$ (ALM), $6.9 \cdot 10^{-4}$ (BMP) and
   $1.3 \cdot 10^{-3}$ (cheap) times `tol`. It also bounds the spread
   ($\le 0.33$ `tol` down to $10^{-10}$), so the iterates agree when it
   stops. Its median number of iterations is that of master, or one more.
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
4. **spread (#534) guarantees both the returned mean and the agreement of the
   iterates, with the fewest iterations for BMP and cheap.** Worst error at
   `tol` from $10^{-2}$ to $10^{-10}$: $0.50$ `tol` (ALM), $0.14$ `tol` (BMP)
   and $0.28$ `tol` (cheap); with a zero first weight, BMP stops within
   $0.035$ `tol` at `tol=1e-8`. By construction, the iterates agree to `tol`
   when it stops. Its median number of iterations is at most that of master,
   and one or two fewer than max; for BMP and cheap it is the smallest of the
   four criteria, while mean needs half as many for ALM. With the inner means
   of the branch of pyRiemann#534, which stop on the spread too (`PYTHONPATH`
   pointing to a checkout of that branch), the worst ALM error at `tol=1e-10`
   is $0.75$ `tol`, the value quoted in the review; the conclusions do not
   change.
5. **Below about $10^{-11}$, no criterion can guarantee `tol`.** At `tol=1e-12`
   and `1e-14`, max, mean and spread return errors of 1.6 to 50 times `tol` (rounding,
   condition number $10^6$), and in 18 to 54 % of the cases the criterion
   never falls below $10^{-14}$ within the run, so that pyRiemann would stop
   at `maxiter` with a warning. This concerns the default `tol=1e-14` of `mean_alm`.

## Outcome for pyRiemann#534

- pyRiemann#534 adopts **spread**, suggested by fph: like **max**, it fixes
  the failure of master with a zero weight and guarantees that the iterates
  agree when it stops, and it stops one or two iterations earlier.
- **mean** would halve the iterations of ALM, but lets the iterates disagree
  when it stops.
- The default `tol=1e-14` of `mean_alm` is below the attainable accuracy of
  ill-conditioned inputs; `1e-10` to `1e-12` would avoid spurious warnings.
