# Report update plan (2026-12-17)

The pre-release `report-2026-12-17` was compiled from the 12-14 data: one
run per value of `maxiter`, on a geometric grid of ratio 1.5. Since then:

- the exact replay (12-16, jobs 1059082-1059085): one run per mean, every
  iterate recorded by a callback, a rule stopping at the first iterate
  where its criterion is below `tol`, as pyRiemann does;
- the criteria of pyRiemann#534 on the iterates of ALM, BMP and cheap
  (12-17, jobs 1060605-1060608): `first_update` (pyRiemann master),
  `spread_iteration` (fph, adopted by #534), `spread_progression_max` and
  `spread_progression_mean` (qbarthelemy), with the references of BMP and
  cheap after 50 iterations;
- the all-iterates study with the same criteria
  ([../convergence-all-iterates.md](../convergence-all-iterates.md)).

Nothing in `docs/report/report.typ` changes before the decisions of part B.

## A. What the exact replay changes

Recommended rule of each mean at `tol = 1e-8`, all datasets: share of runs
that never stop, that stop early (error above 10 `tol`), and 95th
percentile of error / `tol` (p95).

| mean | rule | grid (12-14) | every iterate (12-16) | |
|---|---|---|---|---|
| riemann | residual | 1 % / 0 % / 0.50 | 1 % / 0 % / 0.82 | holds |
| logdet | step length | 0 / 0 / 0.80 | 0.2 / 0 / 2.9 | holds, numbers change |
| power | residual | 0 / 0 / 0.84 and 1.3 | 0-0.6 / 0 / 1.9 and 1.8 | holds |
| wasserstein (SPD) | step length | 0 / 0 / 0.10 | 10.7 / 0 / 0.27 | never on Simulated (50 %) and TEP, see B1 |
| wasserstein rank=data (PSD) | relative BW gradient | 0 / 0 / 1.2 | 3.0 / 13 / 24 | breaks, see B1 and B4 |
| thompson | none | unmeasurable | never in 92-100 % | holds, now measured |
| ale | step length | 0 / 0 / 0.04 | 0 / 0 / 0.13 | holds |
| masked, NaN | gradient norm | 0 / 27 / 107 | 0 / 91 / 814 | breaks, see B3 |
| alm | relative update of the mean | p95 0.14 | p95 1.2 | see B2 and C |

The grid located each stop at the next sampled iterate, up to 1.5 times
later: it hid the first crossings, hence smaller errors. The exact replay
is what pyRiemann does, so its numbers replace the grid's everywhere.

## B. Decisions

B1. **Measurability.** A run is measurable at `tol` if
`min_k e_k <= tol / 10`. Over every iterate, the minimum catches lucky dips
below the rounding floor: the runs at the floor now count, and their
criterion never gets below `tol` (Wasserstein: half of the Simulated runs,
presumably those of condition number 1e6, and TEP; 133 runs unmeasurable on
the grid, 7 now). Proposal: the floor is the median of `e_k` over the last 10 %
of the iterates, robust to these dips. This needs only a new report job, no
rerun. It may also remove part of the early stops of B4.

B2. **Drift of ALM, BMP and cheap.** After convergence, rounding moves the
mean of the iterates steadily, as equal iterates are all fixed points:
about 4.5e-12 per iteration for BMP (Simulated, 16 channels, condition
number 1e6) and, estimated from the distances of the iterates 25 and 50 to
the 100th, up to 2.2e-10 for ALM. The references of BMP and cheap are now taken
after 50 iterations, their default `maxiter` (commit 60cbca3): the drift
inflated their 1e-10 results. ALM keeps its defaults (100 iterations,
`tol = 1e-14`), so its stops (20 to 30 iterations) are measured against a
reference shifted by up to 1.6e-8. Options: (i) keep it and state the limit;
(ii) rerun ALM with a 50-iteration reference, about 1 CPU hour.
Proposal: (ii).

B3. **Masked and NaN means.** Every criterion stops early, with p95 near
800 at every tolerance from 1e-6 to 1e-10: slow linear convergence, where
the error is about the step divided by `1 - rate`. No single-step criterion
is calibrated. Proposal: mark them open like Thompson, state the factor,
and name an a posteriori estimate (step times `rate / (1 - rate)`, the rate
estimated from successive steps) as future work, without running it now.

B4. **Fixed-rank Wasserstein on PSD inputs.** Decide after B1: keep the
relative BW gradient if the early stops come from runs at the floor,
otherwise mark it open at 1e-8 and recommend 1e-6.

B5. **Figures.** Keep the redesign of branch `feature/figure-redesign`
(PDF, hollow marks, hatched early zone) or the released design.

## C. ALM, BMP and cheap with the criteria of #534

Jobs 1060605-1060608: ALM and BMP on Simulated (54 runs each), cheap on the
seven families (873 runs). Footprint by GA4HPC (L. Lannelongue, J. Grealey
and M. Inouye, "Green Algorithms: Quantifying the Carbon Footprint of
Computation", Advanced Science 8(12), 2100707, 2021,
doi:10.1002/advs.202100707), configuration 592f8af (8.6 W per core,
PUE 1.56, 33.44 gCO2e/kWh): 0.80 kWh, 27 gCO2e, 103 CPU hours charged. The
135 failed tasks are the PSD configurations, where the three means are
skipped and benchopt exits without results (no traceback in their logs).
The results of the other means are unchanged by the new loader.

On these data, without zero weights, every criterion on the iterates is
calibrated for BMP and cheap at every tolerance from 1e-4 to 1e-10: none
stops early, and the 95th percentile of error / `tol` at 1e-8 is 0.04 (BMP)
and 0.005 (cheap) for each of them. `spread_iteration` stops one iteration
before the progression criteria and `first_update`, on every family (median
3 instead of 4 at 1e-8). For ALM, the criteria on the iterates are
calibrated down to 1e-8 (p95 0.8, median 17 to 18 iterations), and the
update criteria of the returned mean stop after 9 to 10 iterations (p95 1.2
for `rel_update`, 0.8 for `dist_update`); at 1e-10 every criterion stops
early in 7.9 to 10.5 % of the ALM runs, presumably because of the drift of
the reference (B2): in the calibration figure these stops have a criterion
near 1e-12 and an error near 1e-9. For
cheap, TEP is unmeasurable below 1e-6. The zero-weight failure of
`first_update` only shows in the study, whose weights include zeros.

Proposal: recommend `spread_iteration` for the three means, as
pyRiemann#534 does, with `tol = 1e-8` and the default `maxiter`; for ALM,
state that a criterion on the returned mean halves the iterations but lets
the iterates disagree when it stops.

## D. Editorial changes, once B is settled

Done on 2026-12-18 (commits 30197f4 to bdca587), on the released data:
every equation in the notation of qbarthelemy's comment on pyRiemann#534
(matrix index `i` as a subscript from 0, iteration `k` as a superscript,
updates from `k` to `k + 1`, error and criterion as functions of the
iterate), the outcomes in prose, the four criteria of #534 in
@tab-criteria, and floating tables so that no page is half empty.

- Summary and @tab-verdict, @tab-reco: protocol sentence (every iterate,
  one run per mean) and recommendations per A to C.
- @protocol: one run per mean recording every iterate; `M_ref` the last
  valid iterate after `ref_maxiter` (500; ALM 100 or 50 per B2; BMP and
  cheap 50; masked 20000); the stop at the first iterate; @algo-eval
  rewritten; the measurability of B1.
- @results: every table and figure from the new data; the text of each
  mean; @alm rewritten around the four criteria of #534, with a link to the
  study page, the `#todo` removed; @tab-alm and the calibration figure of
  ALM, BMP and cheap with `rel_update`, `first_update`, `spread_iteration`
  and `spread_progression_max` instead of the three update criteria: the
  group `alm_bmp_cheap` of `GROUPS` in `reports/convergence_criteria.py`,
  then a new report job (the data of 1060608 lack these rows).
- @limits: the grid sentence removed; the drift of B2; the code (pyRiemann
  fork `feature/mean-callback`, b45a0d5); the footprint of the runs behind
  the results (12-16: 9.51 kWh, 318 gCO2e, 1206 CPU hours; 12-17: 0.80 kWh, 27 gCO2e,
  103 CPU hours)
  and of the whole study, the 12-14 grid included (3704 CPU hours,
  29.0 kWh, 970 gCO2e).
- @conclusion: the five observations with the new numbers (step length
  p95 2.9 instead of 0.8 at 1e-8; relative update early in 14 % of the
  log-det and 23 % of the Wasserstein runs instead of 4.5 % and 9.6 %; the
  `maxiter` values), and B3.
- Checks: pages printed in their final layout, no half-empty page, no
  orphan title; then a new pre-release and the README link.
