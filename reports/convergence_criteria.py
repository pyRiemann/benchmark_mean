"""Stopping criteria of the iterative means, on the benchmark results.

For every run (dataset, mean, repetition), criterion and tolerance, the
rule ``criterion <= tol`` stops at the first sampled iteration below it;
its quality is the true error there (``dist_ref``), compared with ``tol``
and with the oracle stop (first iteration with an error below ``tol``).
Runs whose rounding floor, the median error over the last tenth of their
iterates, is above ``tol / 10`` are counted as unmeasurable at that
tolerance.

    uv run python -m reports.convergence_criteria RESULTS [RESULTS ...]

RESULTS are parquet files of benchopt or folders of them. Writes
``outputs/report/stops.csv`` (one row per run, criterion and tolerance),
``docs/report/data/summary.csv``, ``headline.csv`` and ``docs/report/calibration_<group>.png``
(``calibration_main.png``: the cases of the main text).
"""

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from benchmark_utils.stopping import CRITERIA, stop_at

TOLS = (1e-2, 1e-4, 1e-6, 1e-8, 1e-10)
EARLY = 10  # an error above EARLY * tol at the stop is an early stop
# three families named in the report: blue, magenta and yellow pass the
# colour-blind checks all-pairs and against the tinted zones (dataviz
# validator, worst Delta E 13.3 between points, 14.7 against the zones); the
# other families are drawn in gray
HIGHLIGHT = {"Simulated": "#257de0", "NATOPS": "#e24d8b", "Salinas": "#f2a600"}
OTHER = "#8a8a8a"
INK2 = "#666666"
# zones, the colours of the result tables: teal below the diagonal (the
# criterion over-estimates the error), vermilion above, deeper with the
# distance to the diagonal, up to ZONE_ALPHA at ZONE_DECADES decades
SAFE, EARLY_ZONE = "#127c74", "#c93d1a"
ZONE_ALPHA, ZONE_DECADES = 0.32, 6
# criteria corrected for a linear convergence, see corrected()
CORRECTED = (
    "dist_update",
    "rel_update",
    "grad_riemann",
    "grad_bw",
    "residual",
)
# group: (means, criteria of the figure, more criteria of the table)
GROUPS = {
    "riemann": (
        ("riemann", "logdet", "power p=0.5", "power p=-0.5"),
        ("residual", "rel_update", "dist_update"),
        ("abs_update",),
    ),
    "wasserstein": (
        (
            "wasserstein",
            "wasserstein_rank rank=full",
            "wasserstein_rank rank=data",
        ),
        ("grad_bw", "rel_update", "dist_update"),
        ("abs_update", "grad_bw_corrected", "dist_update_corrected"),
    ),
    "thompson_ale": (
        ("thompson", "ale"),
        ("abs_update", "rel_update", "dist_update"),
        ("dist_update_corrected", "rel_update_corrected"),
    ),
    "alm_bmp_cheap": (
        ("alm", "bmp", "cheap"),
        # spread_progression_mean stops as the max does
        (
            "first_update",
            "spread_iteration",
            "spread_progression_max",
            "rel_update",
        ),
        (),
    ),
    "masked": (
        ("maskedmean_riemann", "nanmean_riemann"),
        ("residual", "grad_riemann", "rel_update"),
        (
            "abs_update",
            "grad_riemann_corrected",
            "dist_update_corrected",
            "rel_update_corrected",
        ),
    ),
}
# figure of the main text: the two means whose rule changes most
MAIN = (
    ("logdet", ("rel_update", "residual", "dist_update")),
    ("wasserstein", ("grad_bw", "rel_update", "dist_update")),
)


def mean_label(solver_name):
    """``power[crit=None,p=0.5,tol=0.0]`` -> ``power p=0.5``."""
    base = solver_name.split("[")[0]
    extra = re.findall(r"\b(p|rank)=([^,\]]+)", solver_name)
    return " ".join([base] + [f"{k}={v}" for k, v in extra])


def own(crit, mean):
    """Whether ``crit`` vanishes at ``mean``: the Riemannian and BW
    gradients only do at their own means."""
    crit = crit.removesuffix("_corrected")
    if crit == "grad_riemann":
        return mean in ("riemann", "maskedmean_riemann", "nanmean_riemann")
    if crit == "grad_bw":
        return mean.startswith("wasserstein")
    return True


def load(paths):
    """Results of benchopt in ``paths`` (files or directories). The runs
    (dataset, solver, repetition) of a later path replace the same runs of
    earlier ones as a whole, such as a rerun of some means."""
    files = []
    for p in map(Path, paths):
        files += sorted(p.rglob("*.parquet")) if p.is_dir() else [p]
    cols = ["dataset_name", "solver_name", "idx_rep", "stop_val"]
    df = pd.concat(
        pd.read_parquet(f)
        .filter(regex="^(objective_|" + "|".join(cols) + ")")
        .assign(source=i)
        for i, f in enumerate(files)
    )
    df.columns = df.columns.str.removeprefix("objective_")
    last = df.groupby(cols[:3])["source"].transform("max")
    df = df[df["source"] == last].drop(columns="source")
    df["mean"] = df["solver_name"].map(mean_label)
    df["family"] = df["dataset_name"].str.split("[").str[0]
    return df.drop_duplicates(
        ["dataset_name", "solver_name", "idx_rep", "stop_val"]
    )


def _corrected(c, c_prev, consecutive):
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = c / c_prev
        out = np.where(rho < 1, rho / (1 - rho) * c, np.inf)
    return np.where(consecutive & (c_prev > 0) & np.isfinite(c), out, np.nan)


def corrected(k, c):
    """Criterion corrected for a linear convergence, on one run.

    A criterion that contracts by ``rho`` per iteration leaves an error of
    about ``rho / (1 - rho) * c_k`` (@eq-contraction of the report);
    ``rho`` is estimated by the last ratio ``c_k / c_(k-1)``. Infinite where
    the criterion does not decrease (no stop), NaN without the value of the
    previous iteration.

    Parameters
    ----------
    k : ndarray, shape (n_points,)
        Iterations, increasing.
    c : ndarray, shape (n_points,)
        Criterion at each iteration.

    Returns
    -------
    out : ndarray, shape (n_points,)
        Corrected criterion.
    """
    k, c = np.asarray(k, float), np.asarray(c, float)
    c_prev = np.r_[np.nan, c[:-1]]
    consecutive = np.r_[False, np.diff(k) == 1]
    return _corrected(c, c_prev, consecutive)


def add_corrected(df):
    """Columns ``<crit>_corrected`` of the criteria of CORRECTED, see
    corrected(), computed run by run."""
    keys = ["dataset_name", "solver_name", "idx_rep"]
    df = df.sort_values([*keys, "stop_val"])
    g = df.groupby(keys, sort=False)
    consecutive = (df["stop_val"] - g["stop_val"].shift()).to_numpy() == 1
    for crit in CORRECTED:
        if crit in df:
            df[f"{crit}_corrected"] = _corrected(
                df[crit].to_numpy(float),
                g[crit].shift().to_numpy(float),
                consecutive,
            )
    return df


def floor(err):
    """Rounding floor of the error of one run: the median over the last
    tenth of its iterates. The minimum would catch lucky dips below it."""
    err = err[np.isfinite(err)]
    if not len(err):
        return np.nan
    return float(np.median(err[-int(np.ceil(len(err) / 10)) :]))


def stops(df):
    rows = []
    keys = ["dataset_name", "solver_name", "idx_rep"]
    for (dataset, solver, rep), run in df.groupby(keys, sort=False):
        run = run.sort_values("stop_val")
        k = run["stop_val"].to_numpy(float)
        err = run["dist_ref"].to_numpy(float)
        common = {
            "dataset": dataset,
            "mean": run["mean"].iloc[0],
            "family": run["family"].iloc[0],
            "rep": rep,
            # grad_riemann is undefined on PSD inputs only
            "psd": bool(run["grad_riemann"].isna().all()),
            "broke": bool((run["monitor"] == 0).any()),
            "floor": floor(err),
            "k_max": k.max(),
        }
        for crit in (*CRITERIA, *(f"{c}_corrected" for c in CORRECTED)):
            if crit not in run:
                continue
            c = run[crit].to_numpy(float)
            if np.isnan(c).all() or not own(crit, common["mean"]):
                continue
            for tol in TOLS:
                k_stop, err_stop, k_oracle = stop_at(k, err, c, tol)
                rows.append(
                    common
                    | {
                        "crit": crit,
                        "tol": tol,
                        "k_stop": k_stop,
                        "err_stop": err_stop,
                        "k_oracle": k_oracle,
                    }
                )
    return pd.DataFrame(rows)


def summarize(st):
    def one(g):
        tol = g.name[3]  # keys: mean, psd, crit, tol
        ok = g[g["floor"] <= tol / 10]
        stopped = ok.dropna(subset=["k_stop"])
        ratio = stopped["err_stop"] / tol
        over = (stopped["k_stop"] / stopped["k_oracle"]).dropna()
        return pd.Series(
            {
                "runs": len(g),
                "unmeasurable": len(g) - len(ok),
                "never_pct": 100 * ok["k_stop"].isna().mean(),
                "early_pct": 100 * (ratio > EARLY).mean(),
                "err_over_tol_median": ratio.median(),
                "err_over_tol_95": ratio.quantile(0.95),
                "err_over_tol_max": ratio.max(),
                "k_stop_median": stopped["k_stop"].median(),
                "k_stop_max": stopped["k_stop"].max(),
                "k_over_oracle_median": over.median(),
            }
        )

    keys = ["mean", "psd", "crit", "tol"]
    by_family = st.groupby([*keys, "family"]).apply(one, include_groups=False)
    pooled = st.groupby(keys).apply(one, include_groups=False)
    pooled = pooled.assign(family="all").set_index("family", append=True)
    return pd.concat([pooled, by_family]).sort_index()


def headline(summary, tols=(1e-4, 1e-6, 1e-8)):
    """Wide table of the report, pooled over datasets: for each mean and
    criterion of its group (figure and table criteria), the share of runs that
    never stop, that stop early, and the 95th percentile of error / tol, at
    each tolerance. SPD inputs, or PSD inputs for the means run on PSD inputs
    only (``wasserstein_rank rank=data``). Cells are strings, "-" when no
    run is measurable."""
    s = summary.reset_index()
    s = s[s["family"] == "all"].set_index(["mean", "psd", "crit", "tol"])
    rows = []
    for group, (means, crits, extra) in GROUPS.items():
        for mean in means:
            psd = (mean, False, "abs_update", tols[0]) not in s.index
            for crit in dict.fromkeys((*crits, *extra)):
                if (mean, psd, crit, tols[0]) not in s.index:
                    continue
                row = {"group": group, "mean": mean, "psd": psd, "crit": crit}
                for tol in tols:
                    r = s.loc[(mean, psd, crit, tol)]
                    ok = r["runs"] > r["unmeasurable"]
                    row[f"never {tol:.0e}"] = (
                        f"{r['never_pct']:.0f}" if ok else "-"
                    )
                    row[f"early {tol:.0e}"] = (
                        f"{r['early_pct']:.0f}" if ok else "-"
                    )
                    v = r["err_over_tol_95"]
                    # two digits, to tell 1.3 from 1; exponent below 0.01
                    row[f"p95 {tol:.0e}"] = (
                        (
                            "-"
                            if not np.isfinite(v)
                            else f"{v:.2g}"
                            if v >= 0.01
                            else f"{v:.1e}"
                        )
                        if ok
                        else "-"
                    )
                rows.append(row)
    return pd.DataFrame(rows)


def zones(lim, n=400):
    """RGBA background of a calibration panel on log axes ``lim`` x ``lim``:
    white on the diagonal, teal below it and vermilion above it, deeper with
    the number of decades between the error and the criterion."""
    from matplotlib.colors import to_rgb

    u = np.linspace(*np.log10(lim), n)
    r = u[:, None] - u[None, :]  # log10(error / criterion), rows: error
    a = ZONE_ALPHA * np.minimum(np.abs(r) / ZONE_DECADES, 1)
    rgb = np.where((r < 0)[..., None], to_rgb(SAFE), to_rgb(EARLY_ZONE))
    return np.concatenate([rgb, a[..., None]], axis=-1)


def calibration(df, rows, path):
    """Criterion against true error, one row of panels per mean.

    ``rows`` is a sequence of (mean, criteria). Teal: the criterion
    over-estimates the error, a stop is safe; vermilion: the error is larger
    than the criterion, and a stop beyond the dashed line (EARLY times the
    criterion) is early. The shade deepens with the distance to the
    diagonal.
    """
    rows = [(m, c) for m, c in rows if m in set(df["mean"])]
    if not rows:
        return
    n_cols = max(len(c) for _, c in rows)
    fig, axes = plt.subplots(
        len(rows),
        n_cols,
        figsize=(5.5, 1.75 * len(rows) + 0.25),
        sharex=True,
        sharey=True,
        squeeze=False,
    )
    lim = (1e-16, 1e2)
    background = zones(lim)
    edges = np.geomspace(*lim, len(background) + 1)
    families = set(df.loc[df["mean"].isin([m for m, _ in rows]), "family"])
    single = len(families) == 1
    for row, (mean, crits) in zip(axes, rows):
        d = df[(df["mean"] == mean) & (df["stop_val"] > 0)]
        # long names overlap on one line: break every title of the row
        sep = "\n" if len(mean) + max(map(len, crits)) > 78 // n_cols else ": "
        for ax, crit in zip(row, crits):
            # cells uniform in log scale (imshow would resample linearly)
            ax.pcolormesh(
                edges,
                edges,
                background,
                shading="flat",
                rasterized=True,
                zorder=0,
            )
            ax.plot(lim, lim, color=INK2, lw=0.6, zorder=1)
            ax.plot(
                lim,
                [EARLY * lim[0], EARLY * lim[1]],
                color=EARLY_ZONE,
                lw=0.6,
                ls="--",
                zorder=1,
            )
            ax.text(3e-1, 1e-14, "safe", color=INK2, fontsize=6, ha="right")
            ax.text(1e-14, 1e-1, "early", color=INK2, fontsize=6, va="top")
            # gray families first, the highlighted ones on top, in a fixed
            # order: a set has none, and the translucent points blend
            # differently with the drawing order
            order = [
                *sorted(families - set(HIGHLIGHT)),
                *(f for f in HIGHLIGHT if f in families),
            ]
            for fam in order:
                p = d[
                    (d["family"] == fam) & (d[crit] > 0) & (d["dist_ref"] > 0)
                ]
                if p.empty:
                    continue
                if len(p) > 5000:
                    p = p.sample(5000, random_state=0)
                color = INK2 if single else HIGHLIGHT.get(fam, OTHER)
                ax.scatter(
                    p[crit],
                    p["dist_ref"],
                    s=4,
                    color=color,
                    # translucent: overlaps build up colour, showing density
                    alpha=0.25 if fam in HIGHLIGHT else 0.15,
                    lw=0,
                    label=fam if fam in HIGHLIGHT else "other datasets",
                    rasterized=True,
                    zorder=2,
                )
            ax.set(xscale="log", yscale="log", xlim=lim, ylim=lim)
            ax.set_xticks([1e-15, 1e-10, 1e-5, 1])
            ax.set_yticks([1e-15, 1e-10, 1e-5, 1])
            ax.set_title(f"{mean}{sep}{crit}", fontsize=7)
        for ax in row[len(crits) :]:
            ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("criterion", fontsize=7)
    for ax in axes[:, 0]:
        ax.set_ylabel("true error", fontsize=7)
    for ax in axes.flat:
        ax.tick_params(labelsize=6, colors=INK2)
        for spine in ax.spines.values():
            spine.set_color("#c2c2c2")
    seen = {}
    for ax in axes.flat:
        seen.update(zip(*ax.get_legend_handles_labels()[::-1]))
    labels = [f for f in (*HIGHLIGHT, "other datasets") if f in seen]
    if not single:
        legend = fig.legend(
            [seen[f] for f in labels],
            labels,
            loc="lower center",
            ncol=len(labels),
            frameon=False,
            fontsize=7,
            markerscale=4,
            labelcolor=INK2,
        )
        for handle in legend.legend_handles:
            handle.set_alpha(1)
    fig.tight_layout(
        rect=(0, 0 if single else 0.25 / fig.get_figheight(), 1, 1)
    )
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("results", nargs="+")
    args = parser.parse_args()
    df = add_corrected(load(args.results))
    st = stops(df)
    Path("outputs/report").mkdir(parents=True, exist_ok=True)
    st.to_csv("outputs/report/stops.csv", index=False)
    out = Path("docs/report")
    (out / "data").mkdir(parents=True, exist_ok=True)
    summary = summarize(st)
    summary.to_csv(out / "data" / "summary.csv", float_format="%.3g")
    headline(summary).to_csv(out / "data" / "headline.csv", index=False)
    calibration(df, MAIN, out / "calibration_main.png")
    for group, (means, crits, _) in GROUPS.items():
        calibration(
            df, [(m, crits) for m in means], out / f"calibration_{group}.png"
        )


if __name__ == "__main__":
    main()
