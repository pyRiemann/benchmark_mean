// Stopping criteria of pyRiemann's iterative means: report of the benchmark.
// Build: typst compile docs/report/report.typ (tables and figures come from
// `uv run python -m reports.convergence_criteria <merged results>`).

#set document(title: "When to stop pyRiemann's iterative means")
#set page(paper: "a4", margin: (x: 2cm, y: 2.2cm), numbering: "1")
#set text(size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show link: underline

#let todo(body) = text(fill: rgb("#c62828"))[[#body]]
#let bad = rgb("#c62828")

// Table of one group, from data/headline.csv (reports/convergence_criteria.py)
#let crit-table(group) = {
  let rows = csv("data/headline.csv").slice(1).filter(r => r.at(0) == group)
  let num(v) = if v in ("-", "nan", "") { none } else { float(v) }
  let fmt(v) = v.replace(regex("e\+0*"), "e").replace(regex("e-0*"), "e-")
  let cells = ()
  let prev = none
  for r in rows {
    cells.push(if r.at(1) == prev { [] } else { raw(r.at(1)) })
    prev = r.at(1)
    cells.push(raw(r.at(2)))
    for (i, v) in r.slice(3).enumerate() {
      let x = num(v)
      // never and early are percentages, p95 is error / tol
      let worse = x != none and (if calc.rem(i, 3) < 2 { x >= 10 } else { x >= 10 })
      cells.push(if worse { text(fill: bad, weight: "bold", fmt(v)) } else { fmt(v) })
    }
  }
  table(
    columns: (auto, auto) + (1fr,) * 9,
    align: (left, left) + (right,) * 9,
    stroke: none,
    inset: (x: 4pt, y: 2.5pt),
    table.hline(),
    table.header(
      table.cell(rowspan: 2)[*mean*],
      table.cell(rowspan: 2)[*criterion*],
      table.cell(colspan: 3, align: center)[$"tol" = 10^(-4)$],
      table.cell(colspan: 3, align: center)[$10^(-6)$],
      table.cell(colspan: 3, align: center)[$10^(-8)$],
      ..([never], [early], [p95]) * 3,
    ),
    table.hline(stroke: 0.5pt),
    ..cells,
    table.hline(),
  )
}

#align(center)[
  #text(size: 16pt, weight: "bold")[When to stop pyRiemann's iterative means]

  Stopping criteria and default tolerances, from the benchmark
  #link("https://github.com/pyRiemann/benchmark_mean")[`pyRiemann/benchmark_mean`]
  (pyRiemann \#429, \#534)

  December 2026
]

#block(fill: rgb("#fff3e0"), inset: 8pt, radius: 3pt, width: 100%)[
  *Draft.* Built on the Simulated grid and on the masked means of pyRiemann
  master only; BNCI2014_001, the non-EEG datasets and the masked means with
  the corrected descent are still running. Red bracketed notes mark what is
  left.
]

= Summary <summary>

Every iterative mean of pyRiemann stops when a criterion falls below `tol`,
or after `maxiter` iterations. The benchmark records the whole trajectory of
each mean with `tol = 0` and asks, afterwards, which criterion would have
stopped it at the right time: with a true error close to `tol`, without
running much longer than needed. The recommendation for each mean is in the
table below; the rest of the report gives the evidence.

#todo[Provisional, from the Simulated grid: to confirm on BNCI2014_001 and
the non-EEG datasets, then fill maxiter.]

#table(
  columns: (auto, 1fr, 1fr, auto, auto),
  stroke: none,
  inset: (x: 4pt, y: 3pt),
  table.hline(),
  table.header([*mean*], [*pyRiemann today*], [*recommended criterion*], [*tol*], [*maxiter*]),
  table.hline(stroke: 0.5pt),
  [`riemann`], [gradient norm $norm(J)_F$, $10^(-8)$], [keep], [$10^(-8)$], [50],
  [`logdet`], [absolute update, $10^(-4)$], [relative update], [$10^(-8)$], todo[?],
  [`power`], [fixed-point residual, $10^(-9)$], [keep], [$10^(-8)$], [100],
  [`wasserstein`], [absolute $norm(J)_F$, $10^(-8)$], [relative update; factor iteration], [$10^(-8)$], todo[?],
  [`wasserstein`, `rank`], [absolute factor update, $10^(-8)$], [relative BW gradient], [$10^(-8)$], todo[?],
  [`thompson`], [absolute update, $10^(-6)$], [none found], [--], todo[?],
  [`ale`], [$d_R (I, "diag" delta)$, $10^(-6)$], [relative update], [$10^(-8)$], [50],
  [`alm`, `bmp`, `cheap`], [relative update of the first iterate], [relative update of the mean (\#534)], [$10^(-8)$], todo[?],
  [masked, NaN], [direction of master, $10^(-8)$], [gradient norm (corrected descent)], [$10^(-8)$], [$>= 500$],
  table.hline(),
)

Three facts carry most of the table:

- *Absolute criteria fail.* A criterion with a unit, such as
  $norm(M_k - M_(k-1))_F$, depends on the scale of the data. At
  $"tol" = 10^(-6)$, on matrices scaled by $10^(-12)$ it stops after one
  iteration in every run, far too early; on matrices scaled by $10^6$ it
  never stops in a third of the runs; only at scale 1 does it behave
  (`abs_update` rows below). Every recommended criterion is unit-free.
- *Unit-free criteria are calibrated to within a factor of a few.* At the
  stop, the true error is below about $2 dot "tol"$ for 95 % of the runs of
  the relative update and of the fixed-point residuals, for every
  converging mean.
- *Below $10^(-8)$, rounding decides.* The true error of a mean cannot go
  below about $epsilon dot "cond"$ ($epsilon approx 2 dot 10^(-16)$): a
  tolerance under this floor is never reached, whatever the criterion.

= Stopping strategies <strategies>

With $M_k$ the iterate, $Y_i = M_k^(-1/2) X_i M_k^(-1/2)$ the whitened
matrices and $M_"ref"$ the same mean run for 500 iterations, the benchmark
records, at every iteration:

#table(
  columns: (auto, 1fr, auto),
  stroke: none,
  inset: (x: 4pt, y: 3pt),
  table.hline(),
  table.header([*criterion*], [*definition*], [*unit-free*]),
  table.hline(stroke: 0.5pt),
  [`abs_update`], [$norm(M_k - M_(k-1))_F$], [no],
  [`rel_update`], [$norm(M_k - M_(k-1))_F \/ norm(M_(k-1))_F$], [yes],
  [`dist_update`], [step length $d_R (M_k, M_(k-1))$], [yes],
  [`residual`], [residual of the mean's fixed-point equation, whitened (Riemann: $1/K sum_i log Y_i$; log-det: $2/K sum_i (I + Y_i)^(-1) - I$; power: $1/K sum_i Y_i^p - I$; Wasserstein: $1/K sum_i T_i - I$, $T_i$ the transport map)], [yes],
  [`grad_riemann`], [$norm(1/K sum_i log Y_i)_F$, Riemannian gradient of the Karcher cost], [yes],
  [`grad_bw`], [Bures-Wasserstein gradient of the Wasserstein cost, relative to $norm(M_k^(1\/2))_F$], [yes],
  [`cost_excess`], [$F(M_k) \/ F(M_"ref") - 1$, $F$ the mean squared distance], [yes],
  [`dist_ref`], [true error $d_R (M_k, M_"ref")$ (relative BW distance on PSD inputs)], [yes],
  table.hline(),
)

The update criteria (`abs_update`, `rel_update`, `dist_update`) apply to
every mean. The residuals and gradients vanish only at the mean they belong
to, and exist only for the means defined by an equation: Thompson, ALM, BMP,
cheap and ALE have none. `cost_excess` needs $M_"ref"$, it is a diagnostic,
not a usable rule.

= How the criteria are judged <protocol>

- *Runs.* Each mean runs with `tol = 0` and `maxiter = k`, for $k$ sampled
  geometrically (ratio 1.5: 1, 2, 3, 4, 6, 9, 13, 19, ...). Three
  repetitions per dataset configuration.
- *Stop.* For a criterion $c$ and a tolerance $"tol"$, the rule stops at
  the first sampled $k$ with $c(M_k) <= "tol"$. Its *quality* is the true
  error there divided by $"tol"$; *early* means an error above
  $10 dot "tol"$, *never* that the criterion never went below $"tol"$.
  The table columns `p95` give the 95th percentile of error / tol.
- *Oracle.* The ideal stop is the first $k$ with an error below $"tol"$:
  the ratio of the two counts the extra iterations.
- *Unmeasurable runs.* When the true error never goes below
  $"tol" \/ 10$ (rounding floor, or a reference that has not converged),
  the run says nothing at this tolerance and is left out.
- *Invariance.* The Simulated grid scales the matrices by $10^(-12)$, $1$
  and $10^6$ and sets their conditioning to $10^2$ or $10^6$: an
  affine-invariant mean should not notice, a good criterion should not
  either.

The tables pool every dataset (SPD inputs). Bold red cells: 10 % of the runs
or more never stop or stop early, or the 95th percentile of error / tol is
10 or more.

= Results by mean <results>

== Riemann, log-det and power means <riemann>

#crit-table("riemann")

The fixed-point residual of each mean is calibrated: the Riemannian mean's
gradient (`residual`, what `mean_riemann` uses) keeps the error below
$0.6 dot "tol"$ for 95 % of the runs, the residual of the power mean (what
`mean_power` uses, up to $sqrt(n)$) below $2 dot "tol"$. The relative update
is as good for the three means and costs nothing extra. `mean_logdet` stops
today on the absolute update with $"tol" = 10^(-4)$: it stops early or
never in about half the runs.

#figure(image("calibration_riemann.png", width: 100%),
  caption: [Criterion against true error at every iteration, one point per
  iteration and run. Points below the diagonal: the criterion over-estimates
  the error (safe); above: it stops too early.])

== Wasserstein means <wasserstein>

#crit-table("wasserstein")

`mean_wasserstein` stops on $norm(J)_F$, $J$ the Wasserstein gradient,
which scales with $M$. Its relative version (`grad_bw`) under-estimates
the affine-invariant error by a factor 10 to 50 and stops early in 25 to
50 % of the runs: the Bures-Wasserstein metric weighs the small eigenvalues
less than the affine-invariant one. The relative update stays within
$2 dot "tol"$.

*Rounding floor of the log/exp iteration.* Without the `rank` parameter,
`mean_wasserstein` iterates with `log_map_wasserstein` and
`exp_map_wasserstein`, which apply `invsqrtm(M)` and solve a Lyapunov
equation in $M$. Rounding is amplified by about $"cond"(M)$: at condition
number $10^6$ the iterates jitter at a relative BW error of
$2 dot 10^(-10) approx epsilon dot "cond"$ ($d_R approx 3 dot 10^(-5)$),
while the factor iteration of `mean_wasserstein(rank=n)` reaches
$4 dot 10^(-16)$ in 9 iterations, at about half the cost per iteration on this configuration
(`reports/wasserstein_floor.py`). Half of the SPD runs of the log/exp
iteration are unmeasurable for this reason. #todo[Proposal for pyRiemann:
use the factor iteration for SPD inputs too.]

*PSD inputs.* On rank-deficient inputs, only the fixed-rank mean with the
rank of the data converges reliably; there, the relative BW gradient is
calibrated (95 % of the errors below $2.3 dot "tol"$ at $10^(-8)$, 15
unmeasurable runs out of 324 at $10^(-6)$). #todo[maxiter: up to 474
iterations at $10^(-8)$ on PSD inputs, against 50 by default.]

#figure(image("calibration_wasserstein.png", width: 100%),
  caption: [As above, Wasserstein means.])

== Thompson and ALE means <thompson>

#crit-table("thompson_ale")

The inductive Thompson mean converges sublinearly: after 500 iterations,
the reference is not converged below about $10^(-4)$, so the runs are
unmeasurable at smaller tolerances. At $10^(-4)$, every criterion stops
early: the update shrinks faster than the error. No criterion can be
recommended; #todo[options: a fixed number of sweeps, or a criterion
on the change over a window of iterations.]

The ALE mean is calibrated with the relative update (95 % below
$1.3 dot "tol"$) and the step length. #todo[Its own criterion
$d_R (I, "diag" delta)$ is not recorded by the benchmark.]

== ALM, BMP and cheap means <alm>

#crit-table("alm_bmp_cheap")

These means iterate on $K$ matrices at once. The relative update of the
mean of the iterates is calibrated, and over-estimates the error by orders
of magnitude for BMP and cheap, which converge superlinearly; the
criterion pyRiemann uses today, on the first iterate only, is analysed in
the \#534 report. #todo[Link the \#534 report and its conclusion.]

== Masked and NaN Riemannian means <masked>

On pyRiemann master, `maskedmean_riemann` breaks down (non-finite or
non-positive-definite iterate) in every run of the Masked dataset, its
criteria staying between 0.2 and 9, and `nanmean_riemann` gives no
measurable run. The direction master follows,
$M_i^(1/2) L_i M_i^(1/2)$ lifted by the masks, does not vanish at the
minimiser of the masked cost: its whitened norm stays near 4 in the runs
below. The corrected descent of `bugfix/maskedmean-riemann-gradient` (job
1057584) uses the Riemannian gradient of the masked cost, with
backtracking, and neither mean breaks down any more.

The figures below are from job 1057815, whose reference is the mean
after 20000 iterations (rounding floor $10^(-11)$).

- *keep = 0.8.* Every electrode pair is observed together in at least one
  group. The descent converges linearly: the median $d_R$ to the
  reference is $10^(-4)$ ($n = 100$) and $2.5 dot 10^(-5)$ ($n = 576$)
  after 94 iterations, and reaches the rounding floor by 316 iterations.
  The gradient norm (equal to the affine-invariant update for this
  descent) stops at $"tol" = 10^(-8)$ with a median error of $0.36 dot
  "tol"$ (95th percentile $7 dot "tol"$), after up to 474 iterations: the
  default `maxiter=100` is short.
- *keep = 0.5.* 61 of the 231 electrode pairs are never observed
  together. The convergence is still linear, but slow: rate about
  $0.998$ ($n = 100$) and $0.9965$ ($n = 576$) per iteration, the mean
  being ill-conditioned (smallest eigenvalue about $10^(-4)$). The error
  is then about $1 \/ (1 - rho)$ times the gradient norm (600 and 285
  times), and every criterion stops early: 95th percentile of the error
  between $126 dot "tol"$ and $480 dot "tol"$. Reaching an error of
  $10^(-8)$ takes about 8000 iterations on $n = 100$. With the default
  `maxiter=100`, the mean is still at $d_R approx 0.6$ ($n = 100$) and
  $0.2$ ($n = 576$) from its limit.
- The relative update stops $10^3$ to $10^5$ times too early: the update
  concentrates on the small eigenvalues, invisible in the Frobenius norm.
  The direction of master does not vanish at the minimiser and cannot
  serve as a criterion.

*Recommendation.* Keep the gradient norm with $"tol" = 10^(-8)$ and raise
`maxiter` to at least 500. When the masks leave pairs of electrodes never
observed together, the gradient norm underestimates the error by
$1 \/ (1 - rho)$: a stop on $Delta_k hat(rho) \/ (1 - hat(rho)) <= "tol"$,
with $hat(rho) = Delta_k \/ Delta_(k-1)$ the observed contraction of the
update $Delta_k$, is a candidate, not benchmarked here.

= Coverage <coverage>

#todo[Table of the datasets (size, number of matrices, conditioning,
dispersion), and the dispersion and conditioning of each dataset over the
Simulated grid.]

= Limits <limits>

- *Reference.* The true error is measured against the same mean run for
  500 iterations. A mean that has not converged after 500 iterations
  (Thompson) cannot be judged below its reference error.
- *One metric.* The error is affine-invariant on SPD inputs for every mean,
  including the Wasserstein ones, whose natural metric weighs small
  eigenvalues less.
- *Sampling.* Stops are located on the geometric grid of $k$ (ratio 1.5):
  the extra iterations are known within a factor 1.5.
- *Versions.* pyRiemann master at commit `49fad2b`; masked means rerun from
  `bugfix/maskedmean-riemann-gradient` at `0dcfa45`. #todo[Environment,
  compute time and GA4HPC footprint of the runs.]
