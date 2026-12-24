// Stopping criteria of pyRiemann's iterative means: report of the benchmark.
// Build: typst compile docs/report/report.typ (tables and figures come from
// `uv run python -m reports.convergence_criteria <merged results>` and
// `reports/dataset_figure.py`).

#import "@preview/bloated-neurips:0.8.0": appendix, neurips2026
#import "@preview/lovelace:0.3.1": pseudocode-list

#show: neurips2026.with(
  title: [Revisiting the stopping criteria of iterative means],
  authors: (((name: "pyRiemann", affl: ()),), (:)),
  keywords: ("SPD matrices", "Riemannian mean", "stopping criterion", "benchmark"),
  abstract: [
    Every iterative mean of pyRiemann stops when a criterion falls below a
    tolerance `tol`, or after `maxiter` iterations. The objective is to find,
    for each mean, a criterion that ensures fast and accurate convergence:
    a stop as soon as the error falls below `tol`, and not before, whatever
    the scale and the conditioning of the data. Nine stopping criteria are
    benchmarked on the trajectories of eleven iterative means, on simulated
    matrices and on six application datasets (EEG, a simulated industrial
    process, satellite time series, a hyperspectral image, motion capture),
    with up to 873 runs per mean. Rounding bounds the reachable error at
    about $epsilon dot "cond"(M)$, which makes $10^(-8)$ the smallest
    tolerance to use on most data. A criterion, a tolerance and a maximum
    number of iterations are recommended for each mean but Thompson's,
    which converges sublinearly. Where a mean converges linearly but
    slowly, as the masked means and the fixed-rank Wasserstein mean on PSD
    inputs, a criterion on a single step is calibrated only once multiplied
    by $hat(rho) \/ (1 - hat(rho))$, $hat(rho)$ its observed contraction
    over the last iteration. These recommendations are implemented
    in pyRiemann\#534, \#537 and \#544.
  ],
  accepted: none,
  bibliography: bibliography("references.bib"),
  aux: (
    get-notice: _ => [Technical report of the benchmark
      #link("https://github.com/pyRiemann/benchmark_mean")[`pyRiemann/benchmark_mean`], December 2026.],
  ),
)

#show table: set par(justify: false)
// keep each heading on the page of its first paragraph
#show heading: it => block(sticky: true, it)

#let todo(body) = text(fill: rgb("#c62828"))[[#body]]
#let bad = rgb("#c62828")
// 95th percentile of q in the result tables: dark green up to 1, light
// green below 10, red from 10 as its order of magnitude, as in the report
// of benchmark_jointdiag (L* 50 and 64, the dark green no longer close to
// black)
#let q-good = rgb("#008763")
#let q-fair = rgb("#4DAF4A")
// order of magnitude of a ratio of at least 10: > 10, > 10^2...
#let order(x) = {
  let e = calc.floor(calc.log(x, base: 10))
  [#sym.gt#h(0.15em)#if e == 1 [10] else [10#super[#e]]]
}

// Squares of the result tables: teal / vermilion, checked for colour-blind
// readers (dataviz validator, worst pair Delta E 8.5)
#let sq-fill = (
  good: rgb("#127c74"),
  fair: rgb("#86cfc6"),
  some: rgb("#f5b088"),
  poor: rgb("#c93d1a"),
  empty: white,
)
#let mk-stroke(c) = if c == "empty" { 0.45pt + rgb("#5f5f5f") } else { 0.3pt + rgb("#8c8c8c") }
#let sq(c) = box(width: 5pt, height: 5pt, baseline: -0.5pt, fill: sq-fill.at(c), stroke: mk-stroke(c))
#let families = ("Simulated", "RiemannianGaussian", "BNCI2014_001", "TEP", "BreizhCrops", "Salinas", "NATOPS")
// one shape per family, in the order of `families`: the shape says the
// family, the fill the category
#let shapes = ("square", "circle", "up", "diamond", "down", "left", "right")
#let mk(f, c: "empty") = {
  let s = 6pt
  let fill = sq-fill.at(c)
  let stroke = mk-stroke(c)
  let shape = shapes.at(families.position(x => x == f))
  let tri(..pts) = polygon(fill: fill, stroke: stroke, ..pts.pos().map(((x, y)) => (x * s, y * s)))
  let body = if shape == "square" { square(size: 0.84 * s, fill: fill, stroke: stroke) }
    else if shape == "circle" { circle(radius: 0.47 * s, fill: fill, stroke: stroke) }
    else if shape == "diamond" { tri((0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5)) }
    else if shape == "up" { tri((0, 0.93), (0.5, 0.07), (1, 0.93)) }
    else if shape == "down" { tri((0, 0.07), (1, 0.07), (0.5, 0.93)) }
    else if shape == "left" { tri((0.93, 0), (0.93, 1), (0.07, 0.5)) }
    else { tri((0.07, 0), (0.07, 1), (0.93, 0.5)) }
  box(width: s, height: s, baseline: -0.5pt, align(center + horizon, body))
}
// legend of the shapes
#let family-legend = families.map(f => [#mk(f)~#f]).join([, ])
#let by-family = {
  let d = (:)
  for r in csv("data/summary.csv", row-type: dictionary) {
    d.insert((r.mean, r.psd, r.crit, r.tol, r.family).join("|"), r)
  }
  d
}
// category of the stops of one mean, criterion and tolerance on one family
#let category(r) = {
  if r.runs == r.unmeasurable { return "empty" }
  let pct(v) = if v in ("", "nan") { 0 } else { float(v) }
  let never = pct(r.never_pct)
  let early = pct(r.early_pct)
  if calc.max(never, early) >= 10 { "poor" } else if never > 0 or early > 0 { "some" } else if float(r.err_over_tol_max) <= 1 { "good" } else { "fair" }
}

// Rows of the decision for each mean (key: mean|psd): the criterion
// recommended in @tab-reco, in bold, and the current rule of pyRiemann,
// with a dagger, when the tables have them (the Wasserstein and ALE rules
// are not among the benchmarked criteria); none where the criterion is open
#let decision = (
  "riemann|False": (rec: "residual", cur: "residual"),
  "logdet|False": (rec: "dist_update", cur: "abs_update"),
  "power p=0.5|False": (rec: "residual", cur: "residual"),
  "power p=-0.5|False": (rec: "residual", cur: "residual"),
  "wasserstein|False": (rec: "dist_update", cur: none),
  "wasserstein_rank rank=full|False": (rec: "dist_update", cur: none),
  "wasserstein_rank rank=data|True": (rec: "dist_update_corrected", cur: none),
  "thompson|False": (rec: none, cur: "abs_update"),
  "ale|False": (rec: "dist_update", cur: none),
  "alm|False": (rec: "spread_iteration", cur: "first_update"),
  "bmp|False": (rec: "spread_iteration", cur: "first_update"),
  "cheap|False": (rec: "spread_iteration", cur: "first_update"),
)

// Table of one group, from data/headline.csv and data/summary.csv
// (reports/convergence_criteria.py)
#let crit-table(group) = {
  let rows = csv("data/headline.csv", row-type: dictionary).filter(r => r.group == group)
  let fmt(v) = v.replace(regex("e\+0*"), "e").replace(regex("e-0*"), "e-")
  let cells = ()
  let prev = none
  let j = 0
  for r in rows {
    // a mean's name on its first row, its parameters and the PSD inputs on
    // the next ones
    let key = r.mean + "|" + r.psd
    if key != prev and prev != none {
      cells.push(table.hline(stroke: 0.5pt + rgb("#707070")))
    }
    j = if key == prev { j + 1 } else { 0 }
    prev = key
    let parts = r.mean.split(" ").map(raw) + if r.psd == "True" { ([PSD inputs],) } else { () }
    cells.push(if j < parts.len() { parts.at(j) } else { [] })
    let dec = decision.at(key, default: (rec: none, cur: none))
    let rec = r.crit == dec.rec
    let w = if rec { "bold" } else { "regular" }
    cells.push(text(weight: w, raw(r.crit)) + if r.crit == dec.cur { [~†] })
    for (tol, col) in (("0.0001", "1e-04"), ("1e-06", "1e-06"), ("1e-08", "1e-08")) {
      let squares = families.map(f => {
        let s = by-family.at((r.mean, r.psd, r.crit, tol, f).join("|"), default: none)
        if s == none { h(6pt) } else { mk(f, c: category(s)) }
      })
      let p95 = r.at("p95 " + col)
      // colour from the unrounded value, so that 1.04 is not taken for 1
      let x = by-family.at((r.mean, r.psd, r.crit, tol, "all").join("|")).err_over_tol_95
      let num = if p95 == "-" { [–] }
        else if float(x) >= 10 { text(fill: bad, order(float(x))) }
        else { text(fill: if float(x) <= 1 { q-good } else { q-fair }, weight: w, fmt(p95)) }
      cells.push(box(stack(dir: ltr, spacing: 0.5pt, ..squares)) + h(2pt) + box(width: 2.8em, align(right, num)))
    }
  }
  table(
    columns: (auto, auto) + (1fr,) * 3,
    align: (left, left) + (right,) * 3,
    stroke: none,
    inset: (x: 3pt, y: 2.5pt),
    table.hline(),
    table.header(
      [*mean*], [*criterion*], [$"tol" = 10^(-4)$], [$10^(-6)$], [$10^(-8)$],
    ),
    table.hline(stroke: 0.5pt),
    ..cells,
    table.hline(),
  )
}

#block(fill: rgb("#fff3e0"), inset: 8pt, radius: 3pt, width: 100%)[
  *Draft for review.* All datasets are in (8 families, up to 873 SPD runs
  per mean).
]

= Summary <summary>

Every iterative mean of pyRiemann stops when a criterion falls below `tol`,
or after `maxiter` iterations. This report benchmarks nine stopping criteria
on the eleven iterative means of pyRiemann (@means, @strategies). Each mean
is run once with `tol = 0`, every iterate is recorded, and each criterion
is replayed afterwards to see whether it would have stopped the mean at the
right time: with a true error, measured against the last iterate of the
same run, close to `tol`, and without running much longer than needed
(@fig-trajectory, @protocol). The
data vary what matters for convergence (@datasets): simulated matrices of
controlled scale and conditioning, clouds of matrices with outliers, and
six application datasets, EEG motor imagery with and without missing
channels, simulations of an industrial process, Sentinel-2 crop time
series, a hyperspectral image and motion capture, with condition numbers up
to $2 dot 10^10$ and up to 873 runs per mean. @tab-verdict proposes whether
the stopping rule of each mean should be kept; @conclusion gives the
observations behind it and the criterion, tolerance and maximum number of
iterations recommended for each mean.

#figure(
  placement: auto,
  image("trajectory.png", width: 100%),
  caption: [The protocol on the Riemannian mean of 500 SPD matrices of size
    $2 times 2$. (a) Iterates and reference $M_"ref"$ in the SPD cone. (b)
    Error and criteria of two rules along the iterations: the absolute
    update with $"tol" = 10^(-4)$ stops at $k^* = 1$ with an error
    $2 dot 10^3 dot "tol"$, the step length with $"tol" = 10^(-8)$ at
    $k^* = 8$ with an error $0.2 dot "tol"$. Details in @fig-details[Appendix].],
) <fig-trajectory>

#figure(
  table(
    columns: (auto, auto, 1fr, auto),
    align: left,
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    table.hline(),
    table.header([*mean*], [*proposition*], [*what changes*], [*pyRiemann*]),
    table.hline(stroke: 0.5pt),
    [`riemann`], [keep], [--], [--],
    [`logdet`], [change], [step length instead of the absolute update, `maxiter` 200], [\#537],
    [`power`], [keep], [--], [\#537],
    [`wasserstein`], [change], [step length; factor iteration for SPD inputs too], [\#537],
    [`wasserstein`, `rank`], [change], [step length on SPD inputs, corrected step length on PSD inputs; `maxiter` 2500], [\#537],
    [`thompson`], [open], [no calibrated criterion found], [\#537],
    [`ale`], [change], [step length, `maxiter` 100], [\#537],
    [`alm`, `bmp`, `cheap`], [change], [spread of the iterates around their mean, `spread_iteration`; `maxiter` 50 for ALM], [\#534, \#537],
    [masked, NaN], [change], [corrected descent, corrected gradient norm; `maxiter` 1000], [\#544],
    table.hline(),
  ),
  caption: [Keep or change the stopping criterion of each mean, and the
    pull request of pyRiemann that implements the change. The recommended
    tolerance is $10^(-8)$ wherever a criterion is recommended.],
) <tab-verdict>

= Means and distances <means>

pyRiemann has eleven iterative means (@tab-means). Most minimise a weighted
sum of squared distances or divergences to the matrices $X_i$; the others
are the limit of a recursion. Their equivariances, under the
transformations recalled in @tab-transformations and listed for each mean in
@tab-equivariance (in the appendix), say which criteria can be independent
of the data. A mean equivariant under congruence,
$X_i |-> A X_i A^T$ with $A$ invertible, returns $A M A^T$ for the
transformed matrices; started from the Euclidean mean, which is also
equivariant, its iterates transform in the same way, and a criterion
invariant under congruence then takes the same values whatever the scale
and the conditioning of the data. The Riemann, log-det, power, Thompson,
ALM and BMP means are equivariant under congruence, ALE approximately, and
the Wasserstein mean under orthogonal congruences only.

#figure(
  placement: auto,
  text(size: 9pt, table(
    columns: (auto, 2.3fr, 1fr),
    align: left,
    stroke: none,
    inset: (x: 3pt, y: 3pt),
    table.hline(),
    table.header([*mean*], [*definition*], [*current rule*]),
    table.hline(stroke: 0.5pt),
    [`riemann`], [$arg min_M sum_i w_i d_R^2 (M, X_i)$,
      $d_R (A, B) = norm(log(A^(-1/2) B A^(-1/2)))_F$
      @fletcher2004 @congedo2015],
      [$norm(J)_F$, $10^(-8)$, 50],
    [`logdet`], [$arg min_M sum_i w_i d_S^2 (M, X_i)$,
      $d_S^2 (A, B) = log det (A + B)/2 - 1/2 log det A B$ @sra2012],
      [abs. update, $10^(-4)$, 50],
    [`power`], [fixed point of $M = sum_i w_i M \#_p X_i$, $p in [-1, 1]$,
      $A \#_p B = A^(1/2) (A^(-1/2) B A^(-1/2))^p A^(1/2)$
      @lim2012 @congedo2017],
      [residual, $10^(-9)$, 100],
    [`wasserstein`], [$arg min_M sum_i w_i d_"BW"^2 (M, X_i)$,
      $d_"BW"^2 (A, B) = tr A + tr B - 2 tr (A^(1/2) B A^(1/2))^(1/2)$
      @agueh2011; PSD inputs @zheng2023, fixed rank with `rank`
      @massart2020],
      [$norm(J)_F$, $10^(-8)$, 50],
    [`thompson`], [inductive mean: cyclic steps of size $1 \/ (k + 1)$ along
      the geodesics of the Thompson metric @mostajeran2024],
      [abs. update, $10^(-6)$, 50],
    [`ale`], [$B^(-1) exp(sum_i w_i log(B X_i B^T)) B^(-T)$, $B$ an
      approximate joint diagonaliser of the $X_i$ @congedo2015],
      [$d_R (I, "diag" delta)$, $10^(-6)$, 50],
    [`alm`, `bmp`], [recursive geometric means of Ando, Li and Mathias
      @ando2004, and of Bini, Meini and Poloni @bini2010, iterating on $K$
      matrices $M_i^k$],
      [`first_update`, $10^(-14)$ and $10^(-7)$, 100 and 50],
    [`cheap`], [cheap mean of Bini and Iannazzo @bini2011, iterating on
      $K$ matrices $M_i^k$],
      [`first_update`, $10^(-7)$, 50],
    [masked, NaN], [$arg min_M sum_i w_i d_R^2 (U_i^T M U_i, U_i^T X_i U_i)$,
      $U_i$ semi-orthogonal masks of the observed channels @yger2020],
      [descent direction, $10^(-8)$, 100],
    table.hline(),
  )),
  caption: [Iterative means of pyRiemann. Current rule: criterion ($J$ the
    gradient of the mean's cost), default `tol` and `maxiter`.],
) <tab-means>

= Stopping strategies <strategies>

Every iterative mean of pyRiemann follows @algo-mean; the means differ
by their step $T$ and their criterion $c$. As in pyRiemann\#534, $i$
indexes the matrices, as a subscript, and $k$ the iterations, as a
superscript: $M^k$ is the $k$-th iterate, not a power. ALM, BMP and cheap
update $K$ matrices $M_i^k$, $i = 0, dots, K - 1$, at each step and return
their Euclidean mean $macron(M)^k = 1/K sum_i M_i^k$ (@alm).

#figure(
  kind: "algorithm",
  supplement: [Algorithm],
  pseudocode-list(booktabs: true, numbered-title: [Iterative mean with a stopping rule])[
    + *input:* matrices $X_0, dots, X_(K-1)$, weights $w_i$, criterion $c$, `tol`, `maxiter`
    + $M^0 <-$ `init`, the weighted Euclidean mean by default
    + *for* $k = 0, dots, "maxiter" - 1$ *do*
      + $M^(k+1) <- T(M^k)$ #h(1fr) one step: fixed point, gradient or recursion
      + *if* $c(M^(k+1), M^k) <= "tol"$ *then return* $M^(k+1)$
    + *end*
    + *return* $M^"maxiter"$, with a warning: convergence not reached
  ],
) <algo-mean>

With $M^(k+1)$ the new iterate ($macron(M)^(k+1)$ for ALM, BMP and cheap),
$Y_i = (M^(k+1))^(-1/2) X_i (M^(k+1))^(-1/2)$ the whitened matrices and $M_"ref"$ the same mean run for 500 iterations (5000 for Thompson and
for the fixed-rank Wasserstein mean on PSD inputs, 20000 for the masked
means), the benchmark records the criteria of @tab-criteria at every
iteration, on the symmetric parts $(M + M^T) \/ 2$ of the iterates, since
some means return slightly non-symmetric matrices (pyRiemann\#545).

#figure(
  placement: auto,
  table(
    columns: (auto, 1fr, auto, auto),
    align: (left, left, center, center),
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    table.hline(),
    table.header([*criterion*], [*definition*], [*scale-inv.*], [*affine-inv.*]),
    table.hline(stroke: 0.5pt),
    [`abs_update`], [$norm(M^(k+1) - M^k)_F$], [no], [no],
    [`rel_update`], [$norm(M^(k+1) - M^k)_F \/ norm(M^k)_F$], [yes], [no],
    [`dist_update`], [step length $d_R (M^(k+1), M^k)$], [yes], [yes],
    [`first_update`], [$norm(M_0^(k+1) - M_0^k)_2 \/ norm(M_0^k)_2$], [yes], [no],
    [`spread_iteration`], [$max_i norm(M_i^(k+1) - macron(M)^(k+1))_2 \/ norm(macron(M)^(k+1))_2$], [yes], [no],
    [`spread_progression_max`,\ `spread_progression_mean`], [$"fun"_i norm(M_i^(k+1) - M_i^k)_2 \/ norm(M_i^k)_2$, $"fun"$ the max or the mean over $i$], [yes], [no],
    [`residual`], [residual of the mean's fixed-point equation, whitened (Riemann: $1/K sum_i log Y_i$; log-det: $2/K sum_i (I + Y_i)^(-1) - I$; power: $1/K sum_i Y_i^p - I$; Wasserstein: $1/K sum_i T_i - I$, $T_i$ the transport map)], [yes], [yes#super[a]],
    [`grad_riemann`], [$norm(1/K sum_i log Y_i)_F$, Riemannian gradient of the Karcher cost], [yes], [yes],
    [`grad_bw`], [Bures-Wasserstein gradient of the Wasserstein cost, relative to $norm((M^(k+1))^(1\/2))_F$], [yes], [no],
    [`<c>_corrected`], [$hat(rho) \/ (1 - hat(rho)) dot c^(k+1)$, $hat(rho) = c^(k+1) \/ c^k$, for $c$ the step length, the relative update, the residual or a gradient; $+infinity$ when $hat(rho) >= 1$], [as $c$], [as $c$],
    [`cost_excess`], [$F(M^(k+1)) \/ F(M_"ref") - 1$, $F$ the mean squared distance], [yes], [as $F$],
    [`dist_ref`], [true error $d_R (M^(k+1), M_"ref")$ (relative BW distance on PSD inputs)], [yes], [yes#super[b]],
    table.hline(),
  ),
  caption: [Criteria recorded by the benchmark. Scale-invariant: unchanged
    when the matrices are multiplied by $s > 0$ (unit-free); affine-invariant:
    unchanged under congruence, for a mean equivariant under congruence.
    #super[a] Wasserstein: orthogonal congruences only. #super[b] PSD
    inputs: orthogonal congruences only.],
) <tab-criteria>

The update criteria (`abs_update`, `rel_update`, `dist_update`) apply to
every mean, to the returned mean $macron(M)^k$ for ALM, BMP and cheap.
pyRiemann\#537 calls them `"absolute"`, `"relative"` and `"step"`, the
values of its parameter `crit`. The
criteria on the iterates $M_i^k$ of these three means are those of
pyRiemann\#534: `first_update`, the rule of pyRiemann, on the first iterate
only; `spread_iteration`, the spread of the iterates around their mean,
proposed there by fph; and the spread progression, the largest or the mean
relative update of the iterates, proposed by qbarthelemy. The residuals
and gradients vanish only at the mean they belong
to, and exist only for the means defined by an equation: Thompson, ALM, BMP,
cheap and ALE have none. `cost_excess` needs $M_"ref"$: it is a diagnostic,
not a usable rule.

The corrected criteria multiply a criterion $c$ by
$hat(rho) \/ (1 - hat(rho))$, $hat(rho)$ its contraction over the last
iteration: when the iteration contracts distances by $rho$, the error left
after a step is bounded by $rho \/ (1 - rho)$ times the step
(@eq-contraction in @masked). They cost no more than $c$, need its value at
the previous iteration, and never stop while $c$ does not decrease. They
are computed afterwards from the recorded criteria, and listed in the
tables of the means that converge linearly and slowly.

= Evaluation of criteria <protocol>

Each mean runs once per dataset configuration and repetition, three times
per configuration, with `tol = 0`, so that it does not stop before
`maxiter` $= K$, and a callback records every iterate $M^0, dots, M^K$
(@limits). $K$ is 500 for most means, 50 for ALM, BMP and cheap, whose
iterates stop moving after a few tens of iterations, 5000 for Thompson
and for the fixed-rank Wasserstein mean on PSD inputs, and 20000 for the
masked means, which converge slowly. The reference $M_"ref"$ is the last
of these iterates, or the last valid one after a breakdown (an iterate not
finite, or not positive definite on SPD inputs). The error
$e(M^k) = d_R (M^k, M_"ref")$ is thus the distance to where the iteration
stands after $K$ steps, which stands for its limit.

For a criterion $c$ and a tolerance $"tol"$, the rule stops at the first
$k$ with $c(M^k) <= "tol"$, written $k^*$, $c(M^k)$ standing for
$c(M^k, M^(k-1))$: $M^(k^*)$ is what pyRiemann returns with this
criterion, this `tol` and $"maxiter" >= k^*$. The quality of the stop is
the true error there divided by the tolerance, $q = e(M^(k^*)) \/ "tol"$.

Rounding keeps the error of a run above a floor (@conclusion), estimated by
the median error over the last tenth of the iterations,
$ e_"floor" = op("median") { e(M^k) : 0.9 K <= k <= K }. $
Unlike the smallest error, the median ignores the dips of the error below
the floor.

At each tolerance, a run falls in one of five outcomes. It is unmeasurable
when $e_"floor" > "tol" \/ 10$, because of rounding or of a reference that
has not converged: it says nothing at this tolerance and is left out. A
measurable run never stops when $c(M^k) > "tol"$ at every $k$; otherwise it stops early when $q > 10$, within $10 dot "tol"$
when $1 < q <= 10$, and below `tol` when $q <= 1$. The columns `p95` of the
tables give the 95th percentile of $q$ over the measurable runs that stop.
The ideal stop, or oracle, is the first $k$ with $e(M^k) <= "tol"$, written
$k^circle.small$; the ratio $k^* \/ k^circle.small$ counts the extra
iterations.

The Simulated grid scales the matrices by $10^(-12)$, $1$ and $10^6$ and
sets their conditioning to $10^2$ or $10^6$: an affine-invariant mean
should not notice, and a good criterion should not either.

@algo-eval replays a rule offline, from the recorded trajectories.

#figure(
  kind: "algorithm",
  supplement: [Algorithm],
  pseudocode-list(booktabs: true, numbered-title: [Evaluation of a rule $(c, "tol")$ on one run])[
    + run Algorithm 1 with `tol` $= 0$, `maxiter` $= K$; record $M^0, dots, M^K$ #h(1fr) $K = 500$, 50, 5000 or 20000
    + $M_"ref" <- M^K$, or the last valid iterate
    + *for* $k = 1, dots, K$ *do*
      + record $c(M^k)$ and $e(M^k) = d_R (M^k, M_"ref")$
    + *end*
    + *if* $e_"floor" > "tol" \/ 10$ *then* the run is unmeasurable at `tol`
    + $k^* <-$ first $k$ with $c(M^k) <= "tol"$; never if there is none
    + $q <- e(M^(k^*)) \/ "tol"$; outcome: never, early, within $10 dot "tol"$ or below `tol`
    + oracle $k^circle.small <-$ first $k$ with $e(M^k) <= "tol"$; extra iterations $<- k^* \/ k^circle.small$
  ],
) <algo-eval>

In the tables of @results (SPD inputs, but for the last block of
@tab-wasserstein), each cell has one mark per
dataset family (#family-legend), then the 95th percentile of $q$
over all the datasets, in #text(fill: q-good)[dark green] up to 1, in
#text(fill: q-fair)[light green] below 10 and in #text(fill: bad)[red]
from 10, as its order of magnitude ($> 10$, $> 10^2$...). The row of the criterion recommended
for each mean in @tab-reco is in bold, and † marks the current rule of
pyRiemann when it is one of the criteria of the table. The colour of a
mark says how the rule stops on that family, with the outcomes
above: #sq("good") every measurable
run stops below `tol`; #sq("fair") every measurable run stops below or
within $10 dot "tol"$; #sq("some") some runs never stop or stop early;
#sq("poor") 10~% of the runs or more never stop or stop early;
#sq("empty") no measurable run.

= Datasets <datasets>

A criterion is judged on data that differ in what matters for convergence:
scale, dimension, number of matrices, conditioning, rank and missing
channels (@tab-datasets). The simulated grids control scale and
conditioning, so that the unit-free and affine-invariant criteria can be
told apart from the others; the application datasets bring the spectra met in
practice, from satellite covariances of condition number $2 dot 10^2$ to
process covariances in heterogeneous units ($2 dot 10^10$), beyond the EEG
of brain-computer interfaces, the main use of pyRiemann.

#figure(
  placement: auto,
  text(size: 9pt, table(
    columns: (auto, 1.6fr, 1fr),
    align: left,
    stroke: none,
    inset: (x: 3pt, y: 3pt),
    table.hline(),
    table.header([*family*], [*data and matrices*], [*specificity*]),
    table.hline(stroke: 0.5pt),
    [#mk("Simulated") Simulated], [$X_i = s C^(1\/2) exp(sigma S_i) C^(1\/2)$, $S_i$ Wigner
      matrices; PSD inputs projected on a common or random kernel],
      [controls scale and conditioning],
    [#mk("RiemannianGaussian") Riemannian\ Gaussian], [`make_gaussian_blobs` and `make_outliers` of
      pyRiemann: two clouds and outliers],
      [clusters with outliers, as met by classifiers and robust means],
    [#mk("BNCI2014_001") BNCI2014_001], [EEG motor imagery (MOABB), 22 electrodes, 9 subjects;
      SCM, OAS or Ledoit-Wolf covariances of 4 s epochs filtered at 8-32 Hz,
      with or without common average reference],
      [the main use of pyRiemann; the common average reference gives PSD
      matrices],
    [Masked], [BNCI2014_001 subject 1, in 4 groups that observe 50 or 80~% of
      the electrodes],
      [recordings with different montages, for the masked and NaN means],
    [#mk("TEP") TEP], [Tennessee Eastman process simulations @rieth2017, 52
      process variables in their own units; SCM of runs of 500 samples],
      [extreme conditioning from heterogeneous units],
    [#mk("BreizhCrops") BreizhCrops], [Sentinel-2 time series of crop parcels, 13 bands; OAS
      covariances distributed by de Surrel et al. @desurrel2025],
      [satellite time series, well conditioned, used for Riemannian
      Gaussian models],
    [#mk("Salinas") Salinas], [hyperspectral image (204 bands) reduced by PCA to 5 or 16
      components; SCM of the pixels of $9 times 9$ windows],
      [covariances of image patches, as in remote sensing],
    [#mk("NATOPS") NATOPS], [UEA motion capture of gestures, 24 coordinates of the hands
      and arms, 360 series of 51 samples; SCM or OAS],
      [short series: the SCM is ill-conditioned, OAS regularises it],
    table.hline(),
  )),
  caption: [Datasets of the benchmark.],
) <tab-datasets>

Every dataset is run with 3 repetitions per configuration (a new draw or
subset of matrices each time) on the grid of @tab-grid. Condition numbers
are medians over the matrices.

#figure(
  placement: auto,
  table(
    columns: (auto, auto, auto, 1fr, auto),
    align: left,
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    table.hline(),
    table.header([*family*], [*$n$*], [*matrices*], [*grid and conditioning*], [*configs*]),
    table.hline(stroke: 0.5pt),
    [#mk("Simulated") Simulated], [4, 16, 64], [4, 20, 100], [scale $10^(-12)$, 1, $10^6$; condition $10^2$, $10^6$; SPD or PSD inputs (common or independent kernels)], [162],
    [#mk("BNCI2014_001") BNCI2014_001], [22], [20, 100, 576], [9 subjects; SCM, OAS, Ledoit-Wolf; with or without common average reference (PSD); eigenvalues $10^(-2)$ to $10^3$], [162],
    [#mk("RiemannianGaussian") RiemannianGaussian], [4, 8], [20, 100, 200], [dispersion 0.25 or 1, 0 to 4 apart, 0, 5 or 20~% outliers], [81],
    [#mk("TEP") TEP], [52], [20, 100, 200], [fault-free or with faults; condition $2 dot 10^(10)$], [6],
    [#mk("BreizhCrops") BreizhCrops], [13], [20, 100, 200], [condition $2 dot 10^2$], [3],
    [#mk("Salinas") Salinas], [5, 16], [20, 100, 200], [condition $10^3$ to $3 dot 10^4$], [6],
    [#mk("NATOPS") NATOPS], [24], [20, 100, 200], [SCM or OAS; condition $10^6$ or $4 dot 10^2$], [6],
    [Masked], [22], [100, 576], [4 groups, 50~% or 80~% of the electrodes], [4],
    table.hline(),
  ),
  caption: [Grid of each family.],
) <tab-grid>

The 27 RiemannianGaussian configurations of dimension 8 and dispersion
0.25 are missing: `make_gaussian_blobs` of pyRiemann loops forever there.
Its slice sampler starts from $x^0 tilde cal(N)(0, I)$ whatever the
dispersion, and evaluates the density of the log-eigenvalues with
`np.exp`; with $sigma = 0.25 \/ sqrt(8)$ the density underflows to 0 at
$x^0$ in about one draw of five (19~%), each task draws its data several
times, and the shrinkage loop never accepts a point. The same sampler
restarts every sample from $x^0$, so its draws are not a Markov chain: in
dimension 2, their mean is 0.5 to 0.7 away from that of the exact
rejection sampler. The RiemannianGaussian clouds are therefore SPD clouds
of controlled spread rather than exact Riemannian Gaussian samples.

TEP is measurable only at tolerances of $10^(-4)$ and above for
most means, its rounding floor being $epsilon dot "cond" approx 4 dot
10^(-6)$.

= Results by mean <results>

@fig-main shows the cases that decide the recommendations: for the log-det
and Wasserstein means, the relative update and the BW gradient fall in the
early zone on part of the data, the step length does not. @calibration[Appendix] has
the same figure for every mean and criterion of the tables.

#figure(
  placement: auto,
  crit-table("riemann"),
  caption: [Stops of each criterion for the Riemann, log-det and power means (SPD inputs). Marks, one per dataset family: #family-legend. Colour: #sq("good") every stop below `tol`; #sq("fair") none early; #sq("some") some runs never stop or stop early; #sq("poor") 10~% or more; #sq("empty") no measurable run. Number: 95th percentile of $q$, the error over `tol`, over all the datasets (@protocol), in #text(fill: q-good)[dark green] up to 1, #text(fill: q-fair)[light green] below 10, #text(fill: bad)[red] from 10, as its order of magnitude. Bold: the recommended criterion; †: the current rule.],
) <tab-riemann>

#figure(
  placement: auto,
  image("calibration_main.png", width: 100%),
  caption: [Criterion against true error at every iteration, one point per
    iteration and run. Teal, below the diagonal: the criterion
    over-estimates the error, a stop is safe. Vermilion, above it: the error
    exceeds the criterion; beyond the dashed line it is more than ten times
    the criterion, and a stop there is early (as in the tables). The shade
    deepens with the number of decades between the error and the criterion
    (full after 6). The same holds for @fig-riemann to @fig-masked. Simulated, NATOPS and Salinas are
    highlighted, the other datasets are in gray. SPD and PSD runs of the
    Wasserstein mean are drawn together.],
) <fig-main>

== Riemann, log-det and power means <riemann>

The Riemannian gradient (`residual`, what `mean_riemann` uses) keeps
the error below $0.8 dot "tol"$ for 95~% of the runs at $10^(-8)$ (at most
$1.2 dot "tol"$), after at most 20 iterations; the residual of the power
mean (what `mean_power` uses, up to $sqrt(n)$) below $1.9 dot "tol"$ (at
most $2 dot "tol"$). On NATOPS, the Riemannian gradient never falls
below `tol` in 2 of the 18 runs at $10^(-4)$ and $10^(-6)$, and in 9 at
$10^(-8)$, while the error does: the mean is then returned after `maxiter`
iterations, with a warning. Both are kept. The step length is safe for the
power means, but not for the Riemannian mean on the SCM covariances of
NATOPS: the mean converges slowly there, in 90 to 220 iterations to an
error of $10^(-8)$, and the step length stops it early in all 9 runs at
$10^(-8)$, with errors of 11 to 19 times `tol`, of the order of
$rho \/ (1 - rho)$, $rho$ its rate of convergence (@masked).

`mean_logdet` stops today on the absolute update with $"tol" = 10^(-4)$:
it stops early or never in 49~% of the Simulated runs, depending on the
scale of the data, and early in 94~% of the NATOPS runs. Its relative update
stops early in 14~% of the runs at $10^(-8)$ (up to $278 dot "tol"$; 14~%
of the runs on BNCI, 72~% on NATOPS, 83~% on Salinas); its step length
never does (95~% below $2.9 dot "tol"$, at most $7.9 dot "tol"$). The
log-det mean converges slowly on ill-conditioned data: 159 iterations on
NATOPS, 113 on Salinas, against 50 by default.

== Wasserstein means <wasserstein>

#figure(
  placement: auto,
  crit-table("wasserstein"),
  caption: [Same as @tab-riemann, Wasserstein means, without and with the `rank` parameter. The fixed-rank mean is also run on PSD inputs (`rank=data`), where the step length and the error are relative BW distances.],
) <tab-wasserstein>

`mean_wasserstein` stops on $norm(J)_F$, $J$ the Wasserstein gradient,
which scales with $M$. Its relative version (`grad_bw`) under-estimates
the affine-invariant error and stops early in 28 to 36~% of the runs: the
Bures-Wasserstein metric weighs the small eigenvalues less than the
affine-invariant one. The relative update stops early in 12~% of the runs
at $10^(-8)$; the whitened gradient (`residual`, not in the table) and the
step length never do (95~% below $2.2 dot "tol"$ and $0.23 dot "tol"$).

The log/exp iteration has a rounding floor. Without the `rank` parameter,
`mean_wasserstein` iterates with `log_map_wasserstein` and
`exp_map_wasserstein`, which apply `invsqrtm(M)` and solve a Lyapunov
equation in $M$. Rounding is amplified by about $"cond"(M)$: at condition
number $10^6$ the iterates jitter at a relative BW error of
$2 dot 10^(-10) approx epsilon dot "cond"$ ($d_R approx 3 dot 10^(-5)$),
while the factor iteration of `mean_wasserstein(rank=n)` reaches
$4 dot 10^(-16)$ in 9 iterations (`reports/wasserstein_floor.py`). One
of its iterations costs 0.7 times an iteration of the log/exp maps on this
configuration (4 matrices of size 16), but 1.7 times for 100 matrices of
size 22 (pyRiemann\#537). Half of the Simulated SPD runs of the
log/exp iteration are unmeasurable for this reason (81 of 162), and 135 of
873 over all datasets at $10^(-8)$, against 18 for the factor iteration,
all on TEP. On the Tennessee Eastman covariances (condition number
$2 dot 10^(10)$) the log/exp iteration does not settle: its last 50
iterates stay at $d_R approx 2$ from its reference (median over the runs),
against $10^(-8)$ for the factor iteration. The factor iteration is therefore proposed for SPD inputs
too; pyRiemann\#537 uses it.

On rank-deficient (PSD) inputs (last block of @tab-wasserstein), only the
fixed-rank mean with the rank of the data converges reliably; its
reference is taken after 5000 iterations. The relative BW gradient and the
step length stop early in 14 to 16~% of the runs at every tolerance from
$10^(-4)$ to $10^(-8)$, all on Simulated matrices with independent
kernels; on BNCI with common average reference and on Simulated matrices
with a common kernel, neither does. On independent kernels the iteration
converges linearly and slowly: the runs that stop early at $10^(-8)$ need
180 to 2218 iterations to reach this error (more than 500 in 21 of the 162
runs on independent kernels), and the error at the stop of the step length
is 11 to 81 times `tol`, as for the masked means (@masked). The corrected
step length (@strategies) stops early in at most 0.7~% of the runs from
$10^(-4)$ to $10^(-10)$, 95~% of the errors staying below
$2.2 dot "tol"$; on independent kernels it stops at the oracle iteration,
with errors up to $1.0005 dot "tol"$. Its only early stops, 3 of the 162
runs on common kernels at $10^(-8)$ with errors up to $10.7 dot "tol"$,
come in the first 7 iterations, where one ratio is a poor estimate of the
rate. The corrected step length is recommended for this mean, with
`maxiter` 2500 (pyRiemann\#537).

== Thompson and ALE means <thompson>

#figure(
  placement: auto,
  crit-table("thompson_ale"),
  caption: [Same as @tab-riemann, Thompson and ALE means.],
) <tab-thompson>

The inductive Thompson mean converges sublinearly. Its reference is taken
after 5000 iterations: the runs are measurable at $10^(-4)$ (782 of 873),
rarely at $10^(-6)$ (15, on BreizhCrops and the RiemannianGaussian
clouds) and never at $10^(-8)$. At $10^(-4)$, every criterion on one step
stops early, in 49~% (absolute update) to 98~% (relative update) of the
runs: the update shrinks faster than the error. The corrected step length
does not fix it: it stops early in 49~% of the runs at $10^(-4)$, with
errors up to $660 dot "tol"$, on every family but NATOPS; on the 15 runs
measurable at $10^(-6)$ it never does (95~% of the errors below
$1.4 dot "tol"$), with a median of 1.07 times the iterations of the oracle
stop. The correction assumes a fixed rate of contraction, which a
sublinear convergence does not have. No criterion can be recommended from
these runs; `maxiter` is the only control that does what it says.
pyRiemann\#537 stops it on the step length, with its default `tol` and
`maxiter`.

The ALE mean is calibrated with the step length (95~% of the errors
below $0.13 dot "tol"$ at $10^(-8)$) and with the relative update (95~%
below $0.8 dot "tol"$ at $10^(-8)$; at most $9.9 dot "tol"$, on Simulated
at $10^(-4)$). The step length is recommended, for uniformity with the
other means; it needs up to 50 iterations (NATOPS), the default
`maxiter`. Its own criterion $d_R (I, "diag" delta)$ is not
recorded by the benchmark; it is close to the length of the previous step,
so the mean returned one more estimate than needed (pyRiemann\#537).

== ALM, BMP and cheap means <alm>

#figure(
  placement: auto,
  crit-table("alm_bmp_cheap"),
  caption: [Same as @tab-riemann, ALM, BMP and cheap means (Simulated only for ALM and BMP).],
) <tab-alm>

These means iterate on $K$ matrices $M_i^k$ at once and return their
Euclidean mean $macron(M)^k$. The rule of pyRiemann, `first_update`, and
the criteria on the iterates of pyRiemann\#534 are calibrated for the three
means at every tolerance from $10^(-4)$ to $10^(-10)$: none stops early or
never, and the 95th percentile of $q$ at $10^(-8)$ is 0.19 for ALM, 0.04
for BMP and 0.005 for cheap. `spread_iteration` stops one iteration before
the others (median 3 iterations instead of 4 for BMP and cheap at
$10^(-8)$, 17 instead of 18 for ALM), and the iterates agree to `tol` by
construction when it stops; the spread progression stops as
`first_update`, its mean as its maximum. The data of the benchmark have no
zero weight. The study of these criteria on all the iterates
(#link("https://github.com/pyRiemann/benchmark_mean/blob/9b0b362280b9779b74cf1890aa0c9619f4095a24/docs/convergence-all-iterates.md")[`docs/convergence-all-iterates.md`])
adds weights whose first one is zero: after one step, the first iterate of
BMP is then the BMP mean of the other matrices and no longer moves, and
`first_update` returns a mean off by 25 times `tol` at $10^(-8)$, while
`spread_iteration` keeps every error below $0.5 dot "tol"$. It is therefore
recommended, as in pyRiemann\#534, with $"tol" = 10^(-8)$. With it, ALM
stops at $10^(-8)$ after at most 17 iterations in the benchmark, and 27 in
the study of all the iterates, on means of 3 matrices: `maxiter` 50 rather
than 100 suffices, and it also bounds the inner means, which receive it.
pyRiemann\#534 computes the spread in Frobenius norm, 10 to 40 times cheaper than the
spectral norm benchmarked here; in the study, the two stop at the same
iteration in 1184 of 1195 stops, never more than one iteration apart, with
the same worst errors. The relative
update of the returned mean $macron(M)^k$ is calibrated too and halves the
iterations of ALM (9 instead of 17 at $10^(-8)$), but stops while the
iterates still disagree. ALM and BMP are run on the Simulated
configurations with four matrices only, the others being too slow; for
cheap, TEP is unmeasurable below $10^(-6)$.

== Masked and NaN Riemannian means <masked>

On pyRiemann master, `maskedmean_riemann` breaks down (non-finite or
non-positive-definite iterate) in every run of the Masked dataset, its
criteria staying between 0.2 and 9, and `nanmean_riemann` gives no
measurable run. The direction followed by master lifts by the
masks the matrices $(U_i^T M^k U_i)^(1/2) L_i^k (U_i^T M^k U_i)^(1/2)$, with
$L_i^k$ the logarithm of $U_i^T X_i U_i$ whitened by $U_i^T M^k U_i$; it
does not vanish at the minimiser of the masked cost: its whitened norm
stays near 4 in the runs below. The corrected descent of `bugfix/maskedmean-riemann-gradient` (job
1057584) uses the Riemannian gradient of the masked cost, with
backtracking, and neither mean breaks down any more.

The numbers below, and @fig-masked, are from job 1059085, whose reference
is the mean after 20000 iterations (rounding floor $10^(-12)$ to
$5 dot 10^(-11)$). The rate of convergence of a run is measured as
$rho = 10^(-2 \/ (k_8 - k_6))$, with $k_6$ and $k_8$ the first iterations
at which its gradient norm is below $10^(-6)$ and $10^(-8)$.

With keep = 0.8, every electrode pair is observed together in at least one
group. The descent converges linearly, with $rho$ between 0.88 and 0.96.
The gradient norm (equal to the affine-invariant update for this descent)
stops at $"tol" = 10^(-8)$ after 101 to 363 iterations, with an error of 7
to 26 times `tol`: early in 10 of the 12 runs. The default `maxiter=100`
is short.

With keep = 0.5, 61 of the 231 electrode pairs are never observed
together. The convergence is still linear, but slow, with $rho$ between
0.9957 and 0.9984, the mean being ill-conditioned (smallest eigenvalue
about $10^(-4)$). In the 8 runs measurable at $10^(-8)$, the gradient norm
stops after 2600 to 6500 iterations, with an error of 230 to 640 times
`tol`; in the 4 others, the reference has not converged after 20000
iterations. With the default `maxiter=100`, the mean is still at
$d_R approx 0.6$ ($n = 100$) and $0.2$ ($n = 576$) from its limit.

In every measurable run, the error at the stop is
$rho \/ (1 - rho) dot "tol"$ within 13~%. For an iteration
$M^(k+1) = T(M^k)$ whose map contracts distances by $rho < 1$,
$d_R (T(A), T(B)) <= rho dot d_R (A, B)$, the error is bounded by the last
step,
$ e(M^k) <= rho / (1 - rho) dot d_R (M^k, M^(k-1)), $ <eq-contraction>
a bound that is tight when the steps shrink by $rho$ in a fixed direction.
The masked descent reaches it: a criterion on a single step, compared
with `tol` as is, cannot be calibrated when $rho$ is close to 1. The relative update stops
$10^3$ to $3 dot 10^5$ times too early: the update concentrates on the
small eigenvalues, invisible in the Frobenius norm. The direction of master
does not vanish at the minimiser and cannot serve as a criterion.

This candidate is benchmarked as the corrected criteria (@strategies).
The corrected gradient norm never stops early, at any tolerance from
$10^(-2)$ to $10^(-10)$: at $10^(-8)$ its errors are 1.00 to 1.05 times
`tol`, and it stops at the oracle iteration, within 0.5~%, for both values
of keep. The corrected step length does as well up to $10^(-6)$ (errors at
most $1.3 dot "tol"$), with errors up to $2.8 dot "tol"$ at $10^(-8)$; the
corrected relative update keeps the blindness of the Frobenius norm and
stops early in every run. The corrected descent is recommended, with
`maxiter` at least 500 when every pair of electrodes is observed together
(an error of $10^(-8)$ is reached within 446 iterations), more than $10^4$
otherwise (up to 10601), and the corrected gradient norm as its
criterion (pyRiemann\#544).

= Limits <limits>

The true error is measured against the last iterate of the same run,
after 500 iterations for most means: a mean that has not converged by
then cannot be judged below its reference error, such as Thompson's below
$10^(-4)$ even after 5000 iterations. The error is
the affine-invariant distance on SPD inputs for every mean, including the
Wasserstein ones, whose natural metric weighs small eigenvalues less.
Once the iterates of ALM, BMP and cheap are equal, they are all fixed
points, and rounding moves their mean steadily: by about
$4.5 dot 10^(-12)$ per iteration for BMP and up to $2.2 dot 10^(-10)$ for
ALM on Simulated. Their references are therefore taken after 50
iterations; with the 100 iterations of the default `maxiter` of ALM, this
drift made 8 to 11~% of its stops at $10^(-10)$ look early. At
$10^(-10)$, half of the ALM and BMP runs remain unmeasurable.

The runs use the branch `feature/mean-callback` of the fork
`sylvchev/pyRiemann`, whose means call a callback after each iteration:
commit `4686eca`, which includes the corrected descent of the masked means
(`0dcfa45`), and for ALM, BMP and cheap, and for the reruns of Thompson and of the
fixed-rank Wasserstein mean, commit `b45a0d5`, whose callback also
receives the iterates $M_i^k$ (the other means are unchanged). Each SLURM task runs benchopt on one
dataset configuration, and a later run of a mean replaces its earlier
runs. The runs behind the results took 1310 CPU hours charged on the
Margaret cluster (normal partition), 10.3 kWh and 345 gCO2e as estimated by
GA4HPC, the HPC version of Green Algorithms @lannelongue2021, with 8.6 W
per core, PUE 1.56 and 33.44 gCO2e/kWh. The reruns of Thompson and of the fixed-rank Wasserstein mean with
references after 5000 iterations took 418 more CPU hours, 3.3 kWh and
110 gCO2e. The whole study, with a first
campaign that sampled the iterations on a grid (3704 CPU hours, 29.0 kWh,
970 gCO2e) and the tests, took 5632 CPU hours, 45.6 kWh and 1525 gCO2e;
about 6.8 kWh of it went to the 27 tasks that hung in
`make_gaussian_blobs` before they were cancelled. The analysis, run on a
laptop, is not counted.

= Conclusion and recommendations <conclusion>

The recommendations rest on six observations. First, a criterion with a
unit, such as $norm(M^(k+1) - M^k)_F$, depends on the
scale of the data. At $"tol" = 10^(-6)$, on matrices scaled by $10^(-12)$
it stops after one iteration in every run, far too early; on matrices
scaled by $10^6$ it never stops in 37~% of the runs; only at scale 1
does it behave (`abs_update` rows of the tables of @results). Every
recommended criterion is unit-free, and the affine-invariant ones do not
depend on the conditioning of the data either (@tab-criteria).

#figure(
  placement: auto,
  table(
    columns: (auto, 1fr, 1fr, auto, auto),
    align: left,
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    table.hline(),
    table.header([*mean*], [*current rule*], [*recommended criterion*], [*tol*], [*maxiter*]),
    table.hline(stroke: 0.5pt),
    [`riemann`], [gradient norm $norm(J)_F$, $10^(-8)$], [keep], [$10^(-8)$], [50],
    [`logdet`], [absolute update, $10^(-4)$], [step length $d_R (M^(k+1), M^k)$], [$10^(-8)$], [200],
    [`power`], [fixed-point residual, $10^(-9)$], [keep], [$10^(-8)$], [100],
    [`wasserstein`], [absolute $norm(J)_F$, $10^(-8)$], [step length; factor iteration], [$10^(-8)$], [2500],
    [`wasserstein`, `rank`], [absolute factor update, $10^(-8)$], [step length (SPD inputs); corrected step length (PSD inputs)], [$10^(-8)$], [2500],
    [`thompson`], [absolute update, $10^(-6)$], [none found], [--], [--],
    [`ale`], [$d_R (I, "diag" delta)$, $10^(-6)$], [step length], [$10^(-8)$], [100],
    [`alm`, `bmp`, `cheap`], [`first_update`, on the first iterate], [`spread_iteration` (\#534)], [$10^(-8)$], [50],
    [masked, NaN], [direction of master, $10^(-8)$], [corrected gradient norm (corrected descent)], [$10^(-8)$], [1000],
    table.hline(),
  ),
  caption: [Recommended stopping rule of each mean.],
) <tab-reco>

Second, the affine-invariant step length $d_R (M^(k+1), M^k)$ is
calibrated wherever the mean converges fast: on SPD inputs it never stops
early at $"tol" >= 10^(-8)$, for any mean but the Thompson and masked
means, on any dataset but one, the SCM covariances of NATOPS for the
Riemannian mean. At $"tol" = 10^(-8)$, 95~% of the errors at the stop are
below $2.9 dot "tol"$ (log-det, the worst case; at most $7.9 dot "tol"$).
The error being itself measured in $d_R$, part of this agreement is by
construction.

Third, no criterion on a single step, compared with `tol` as is, is
calibrated when a mean converges linearly and slowly: the error at the
stop is then about $rho \/ (1 - rho)$ times `tol`, $rho$ the rate of
convergence, as the bound @eq-contraction predicts. It is 7 to 640 times
`tol` for the masked means, 11 to 81 times for the fixed-rank Wasserstein
mean on PSD inputs with independent kernels, and 11 to 19 times for the
Riemannian mean on NATOPS with the step length. Multiplying the criterion
by $hat(rho) \/ (1 - hat(rho))$, $hat(rho)$ its observed contraction,
corrects it: at $10^(-8)$, the corrected gradient norm of the masked
means never stops early, the corrected step length of the fixed-rank mean
does in 0.7~% of the runs, in the first iterations, and both stop at the
oracle iteration on the slow runs; the corrected step length also removes
the 9 early stops of the Riemannian mean on NATOPS. It is recommended for
the masked means and for the fixed-rank mean on PSD inputs; it does not
help Thompson, whose convergence is sublinear (@thompson).

Fourth, the relative update $norm(M^(k+1) - M^k)_F \/ norm(M^k)_F$, as
cheap to compute as the absolute update, stops early on ill-conditioned
data: in 14~% of the log-det runs and 12~% of the Wasserstein runs at
$10^(-8)$, and in every masked run. The Frobenius norm is dominated by the
largest eigenvalues and hides the changes of the small ones, which the
affine-invariant step weighs equally.

Fifth, some default values of `maxiter` are too small. The default (50
for most means, 100 for the power, ALM and masked means) stops log-det
before $10^(-8)$ on NATOPS, Salinas and the RiemannianGaussian clouds (up
to 159 iterations), the fixed-rank Wasserstein mean on PSD inputs (up to
2218), and the masked means everywhere (up to 446 iterations when every
pair of electrodes is observed together, more than $10^4$ otherwise).

Finally, the smallest usable tolerance is about $10^(-8)$, a floor that
follows from rounding, not only from the experiments. A matrix computed with backward-stable operations
(products, eigendecompositions) carries a perturbation $delta M$ with
$norm(delta M)_2 <= gamma epsilon norm(M)_2$, $epsilon approx 2 dot 10^(-16)$
and $gamma$ a modest constant. To first order,
since $norm(M^(-1/2) delta M M^(-1/2))_F <= sqrt(n) norm(M^(-1))_2
norm(delta M)_2$,
$ d_R (M, M + delta M) = norm(M^(-1/2) delta M M^(-1/2))_F
  <= gamma sqrt(n) epsilon "cond"(M), $
and the bound is reached up to the constant when $delta M$ has a
component along the eigenvector of the smallest eigenvalue, which rounding
errors generally have. The error of a mean can thus be neither reached
nor measured much below $epsilon dot "cond"(M)$: $2 dot 10^(-10)$ at
condition number $10^6$, $4 dot 10^(-6)$ on TEP ($2 dot 10^10$). The
floor is an order of magnitude, not a sharp bound: on TEP the iterates of
the Riemannian mean settle within $2.5 dot 10^(-7)$ of their reference
(median over the runs), about a twentieth of $epsilon dot "cond"$, while
slower iterations stall above it (@wasserstein, @datasets). With
condition numbers up to about $10^6$, $10^(-8)$ is the smallest tolerance
that stays above the floor with the margin of $"tol" \/ 10$ the protocol
needs (@protocol); TEP needs $"tol" >= 10^(-4)$.

A stopping rule for an iterative mean of SPD matrices should therefore be
unit-free and, for the affine-invariant means, affine-invariant. The step length
$d_R (M^(k+1), M^k)$ meets both requirements, costs one generalised
eigendecomposition per iteration, and is calibrated wherever the mean
converges fast: it is the recommended rule wherever a mean has no
criterion of its own that does as well. @tab-reco gives the rule for each
mean. For the rules that change, `maxiter` is the next round number above
the largest number of iterations the recommended rule needed at
$10^(-8)$ over all datasets, except the full-rank Wasserstein mean, which
shares the 2500 of the fixed-rank mean, and the masked means, whose 1000
suffices when every pair of electrodes is observed together (446
iterations) but not otherwise (up to 10601); the others keep their
default.

#show: appendix

= Equivariances of the means <equivariances>

A mean $M$ is equivariant under a transformation $g$ of the matrices when
$M(g(X_0), dots, g(X_(K-1))) = g(M(X_0, dots, X_(K-1)))$. @tab-transformations
recalls the transformations, and @tab-equivariance lists the equivariances
of the iterative means. They were checked numerically on random $4 times 4$ matrices: the deviations are
below $10^(-13)$ in $d_R$ where the table gives an equivariance (ALE aside,
its joint diagonaliser being approximate), and between $10^(-2)$ and
$10^(-1)$ where it gives none.

#figure(
  table(
    columns: (auto, auto),
    align: left,
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    table.hline(),
    table.header([*transformation*], [*formulation*]),
    table.hline(stroke: 0.5pt),
    [scaling], [$X_i |-> s X_i$, $s > 0$],
    [congruence], [$X_i |-> A X_i A^T$, $A$ invertible],
    [orthogonal congruence], [$X_i |-> Q X_i Q^T$, $Q$ orthogonal],
    [inversion], [$X_i |-> X_i^(-1)$],
    table.hline(),
  ),
  caption: [Transformations of the matrices.],
) <tab-transformations>

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: left,
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    table.hline(),
    table.header([*mean*], [*scaling*], [*congruence*], [*inversion*]),
    table.hline(stroke: 0.5pt),
    [`riemann`], [yes], [yes], [yes],
    [`logdet`], [yes], [yes], [yes],
    [`power`], [yes], [yes], [maps $p$ to $-p$],
    [`wasserstein`], [yes], [orthogonal only], [no],
    [`thompson`], [yes], [yes], [no],
    [`ale`], [yes], [approximately ($10^(-6)$ to $10^(-4)$)],
      [approximately ($10^(-6)$ to $10^(-4)$)],
    [`alm`, `bmp`], [yes], [yes], [yes],
    [`cheap`], [--], [--], [--],
    [masked, NaN], [--], [--], [--],
    table.hline(),
  ),
  caption: [Equivariances of the iterative means under the
    transformations of @tab-transformations (orthogonal only: under
    orthogonal congruences only). --: not established here (the cheap mean
    did not converge to $10^(-12)$ on the test matrices, the masked mean of
    master breaks down).],
) <tab-equivariance>

// keep the heading with its first figure
#pagebreak(weak: true)
= Calibration figures <calibration>

Same layout and colours as @fig-main, for every mean and criterion of the
tables of @results and for the masked means.

#figure(image("calibration_riemann.png", width: 100%),
  caption: [Riemann, log-det and power means.]) <fig-riemann>

#figure(image("calibration_wasserstein.png", width: 100%),
  caption: [Wasserstein means, without and with the `rank` parameter (full
    rank, and the rank of the data on PSD inputs).]) <fig-wasserstein>

#figure(image("calibration_thompson_ale.png", width: 100%),
  caption: [Thompson and ALE means.]) <fig-thompson>

#figure(image("calibration_alm_bmp_cheap.png", width: 100%),
  caption: [ALM, BMP and cheap means (Simulated only for ALM and
    BMP).]) <fig-alm>

#figure(image("calibration_masked.png", width: 100%),
  caption: [Masked and NaN Riemannian means with the corrected descent,
    Masked dataset (job 1059085).]) <fig-masked>

= Figure 1 in detail <fig-details>

The inputs of @fig-trajectory are 500 matrices of size $2 times 2$ from the
Simulated generator (scale $10^(-12)$, condition number 10, seed 0). The
Riemannian mean is run once with `tol = 0` for 500 iterations, every
iterate recorded, and $M_"ref"$ is the last (@protocol); the figure shows
the first 30, by which the error has reached its floor. It starts from one of the inputs, $X_1$, instead of the
Euclidean mean: on these data the Euclidean mean differs from the
Riemannian mean almost only by a scalar factor, so that the path from it is
a straight ray, bent by 0.1~% of its length; from $X_1$, the first step is
an arc that bows by a quarter of its length.

Panel (a) draws the matrices in the coordinates
$((a_11 - a_22) \/ 2, a_12, (a_11 + a_22) \/ 2)$ of a $2 times 2$
symmetric matrix, where the SPD cone $a_11 a_22 > a_12^2$ is circular, so
that no embedding is needed. It zooms on the path, turned to run
horizontally with its bend upwards, with the inputs near it (in gray) and
the cone (surface and circular sections). The iterates are joined by the
affine-invariant geodesics along which the iteration moves,
$M^(k+1) = (M^k)^(1\/2) exp(nu J^k) (M^k)^(1\/2)$ with $J^k$ the whitened
gradient at $M^k$ and $nu$ the step size of pyRiemann, so that the step
length $d_R (M^(k+1), M^k)$ is the length of each arc. The dashed segment is the
error of the first stop; the second stop (ring) lies on $M_"ref"$ to the
eye.

Panel (b) gives the error and the criteria of the two rules at each $k$.
The absolute update, the rule of the log-det and Thompson means,
has the unit of the data: on data scaled by $10^(-12)$, it is below
$"tol" = 10^(-4)$ from the first iteration, where the error is
$2 dot 10^3$ times `tol`. The step length is unit-free and stops at
$k^* = 8$ with an error $0.16 dot "tol"$, whatever the scale.
