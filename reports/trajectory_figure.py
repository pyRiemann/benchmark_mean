"""Figure of the protocol: the trajectory of a mean, and where two rules stop it.

    python -m reports.trajectory_figure docs/report/trajectory.png

The Riemannian mean of 500 SPD matrices of size 2 x 2 from the Simulated
generator (seed 0) is run with ``tol=0``, every iterate recorded up to the
30th, as in Algorithm 2 of the report. Left: the inputs, the
iterates and the reference mean in the SPD cone, drawn exactly (a 2 x 2
symmetric matrix has three coordinates, no embedding is needed), the
iterates joined by the affine-invariant geodesics the iteration moves along.
Right: the error and the criteria of two rules along the iterations. One
second on a laptop.

The mean starts from one of the inputs, not from the Euclidean mean: on
these data the Euclidean mean differs from the Riemannian mean almost only
by a scalar factor, so that the path from it is a straight ray (bent by
0.1 % of its length); from the input X_1, the first step is a geodesic arc
that bows by a quarter of its length.
"""

import argparse
import warnings
from itertools import pairwise

import numpy as np
from pyriemann.geometry.distance import distance_riemann
from pyriemann.geometry.geodesic import geodesic_riemann
from pyriemann.geometry.mean import mean_riemann

from reports.dataset_figure import get_data

# 2 x 2 matrices, to draw them without embedding; condition 10 puts the
# mean off the axis of the cone (the Riemannian mean is affine-equivariant,
# so the error does not depend on scale and cond)
CONFIG = {
    "n_matrices": 500,
    "n_channels": 2,
    "scale": 1e-12,
    "cond": 1e1,
    "sigma": 1.0,
    "kernel": "none",
}
# every iteration, as in the benchmark; the error reaches its floor by 25,
# and some later steps are exactly 0, out of a log axis
ITERS = tuple(range(1, 31))
REF_ITER = 500
# (label, criterion, tol, colour): a rule with a unit (that of the log-det
# and Thompson means) and the recommended one
RULES = (
    ("absolute update, tol = 1e-4", "abs", 1e-4, "#c93d1a"),
    ("step length, tol = 1e-8", "dist", 1e-8, "#127c74"),
)
INK, INK2, OTHER = "#191919", "#666666", "#9c9c9c"


def trajectory(X, init):
    """Iterates M^k for k = 0 and ITERS, their criteria, M_ref."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Convergence not reached")
        mean = lambda k: mean_riemann(X, tol=0, maxiter=k, init=init)
        M = {0: mean(0)}
        crit = {"abs": [], "dist": []}
        for k in ITERS:
            M[k], prev = mean(k), mean(k - 1)
            crit["abs"].append(np.linalg.norm(M[k] - prev))
            crit["dist"].append(distance_riemann(M[k], prev))
        M_ref = mean(REF_ITER)
    err = np.array([distance_riemann(M[k], M_ref) for k in ITERS])
    return M, M_ref, err, {c: np.array(v) for c, v in crit.items()}


def cone(A):
    """Coordinates of 2 x 2 symmetric matrices in which the SPD cone is the
    circular cone z > sqrt(x^2 + y^2): ((a11 - a22) / 2, a12, (a11 + a22) / 2).
    """
    return np.stack(
        [
            (A[..., 0, 0] - A[..., 1, 1]) / 2,
            A[..., 0, 1],
            (A[..., 0, 0] + A[..., 1, 1]) / 2,
        ],
        axis=-1,
    )


def sci(x):
    """x as 0.3 or 8\\cdot 10^{3}, in mathtext."""
    if 1e-2 <= x < 1e2:
        return f"{x:.1g}"
    e = int(np.floor(np.log10(x)))
    return rf"{x / 10**e:.0f}\cdot 10^{{{e}}}"


def stop(c, tol):
    """Index in ITERS of the first k with c(M^k) <= tol (Algorithm 2)."""
    return int(np.argmax(c <= tol)) if (c <= tol).any() else None


def plot(out):
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import proj3d

    X = get_data("simulated", **CONFIG)["X"]
    # an input whose geodesic to the mean is visibly curved
    M, M_ref, err, crit = trajectory(X, X[1])
    stops = [stop(crit[c], tol) for _, c, tol, _ in RULES]
    for (label, _, tol, _), i in zip(RULES, stops):
        print(f"{label}: k* = {ITERS[i]}, error / tol = {err[i] / tol:.3g}")

    # unit trace of the reference: the drawing does not depend on the scale
    t = np.trace(M_ref)
    Yx, Yref = cone(X / t), cone(M_ref / t)
    Yk = cone(np.stack([M[k] for k in (0, *ITERS)]) / t)
    # each step moves along the geodesic from M^k to M^(k+1)
    ks = (0, *ITERS)
    arc = np.linspace(0, 1, 40)
    Ya = cone(
        np.concatenate(
            [
                np.stack([geodesic_riemann(M[a], M[b], s) for s in arc])
                for a, b in pairwise(ks)
            ]
        )
        / t
    )
    # frame with the path (M^0 -> M_ref) horizontal, centred on the path,
    # and its bend in the plane of the drawing, upwards
    e1 = (Yref - Yk[0]) / np.linalg.norm(Yref - Yk[0])
    bend = (Ya - Yk[0]) - np.outer((Ya - Yk[0]) @ e1, e1)
    e3 = bend[np.argmax(np.linalg.norm(bend, axis=1))]
    e3 /= np.linalg.norm(e3)
    R = np.stack([e1, np.cross(e3, e1), e3], axis=1)
    centre, length = (Yk[0] + Yref) / 2, np.linalg.norm(Yref - Yk[0])

    def rot(P):
        return (np.asarray(P) - centre) @ R

    # box around the path, deep enough below it to reach the cone wall
    lo = np.array([-0.62, -0.7, -0.55]) * length
    hi = np.array([0.62, 0.7, 0.45]) * length

    def clip(P):
        P = rot(P)
        P[~np.all((P >= lo) & (P <= hi), axis=-1)] = np.nan
        return P

    Yx, Yk, Ya, Yref = clip(Yx), rot(Yk), rot(Ya), rot(Yref)

    plt.rcParams.update(
        {
            "font.size": 7,
            "axes.edgecolor": "#c2c2c2",
            "axes.labelcolor": INK2,
            "xtick.color": INK2,
            "ytick.color": INK2,
            "axes.titlesize": 7,
            "axes.titlecolor": INK,
        }
    )
    fig = plt.figure(figsize=(5.5, 2.6))
    gs = fig.add_gridspec(
        1,
        3,
        width_ratios=(1.2, 0.08, 1.3),
        left=0.0,
        right=0.98,
        bottom=0.27,
        top=0.92,
        wspace=0.05,
    )
    col_abs = RULES[0][3]
    col_dist = RULES[1][3]
    ax = fig.add_subplot(gs[0], projection="3d")
    ax.computed_zorder = False
    # the cone a11 a22 > a12^2: translucent surface and circular sections
    h, a = np.meshgrid(
        np.linspace(0.05, 2, 120), np.linspace(0, 2 * np.pi, 73)
    )
    S = clip(np.stack([h * np.cos(a), h * np.sin(a), h], axis=-1))
    ax.plot_surface(
        *np.moveaxis(S, -1, 0), color="#bdbdbd", alpha=0.12, lw=0, shade=False
    )
    a = np.linspace(0, 2 * np.pi, 200)
    for h in np.linspace(0.3, 1.2, 10):
        circle = np.stack(
            [h * np.cos(a), h * np.sin(a), np.full_like(a, h)], -1
        )
        ax.plot(*clip(circle).T, color="#b0b0b0", lw=0.4)
    ax.scatter(*Yx.T, s=5, color=OTHER, alpha=0.4, lw=0, depthshade=False)
    ax.plot(*Ya.T, color=INK2, lw=0.8, zorder=4)
    ax.plot(*Yk.T, color=INK2, lw=0, marker="o", ms=2, zorder=4)
    # the error of a stop is its distance to the reference
    ax.plot(
        *np.stack([Yk[1 + stops[0]], Yref]).T,
        color=col_abs,
        lw=0.8,
        ls="--",
        zorder=4,
    )
    ax.scatter(
        *Yk[1 + stops[0]],
        s=30,
        color=col_abs,
        edgecolor="white",
        linewidth=0.8,
        depthshade=False,
        zorder=5,
    )
    ax.scatter(*Yref, s=40, marker="*", color=INK, depthshade=False, zorder=6)
    # the second stop is at the reference to the eye: a ring around it
    ax.scatter(
        *Yk[1 + stops[1]],
        s=110,
        facecolor="none",
        edgecolor=col_dist,
        linewidth=1.0,
        depthshade=False,
        zorder=7,
    )
    ax.set_title("(a) iterates in the SPD cone (zoom)", pad=0)
    ax.view_init(elev=12, azim=-82)
    ax.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(lo[2], hi[2]))
    ax.set_box_aspect(hi - lo, zoom=1.15)

    def label(P, text, dx, dy, **kw):
        """Text offset in points from the projection of the 3D point P."""
        x, y, _ = proj3d.proj_transform(*P, ax.get_proj())
        ax.annotate(
            text,
            (x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6,
            color=INK,
            **kw,
        )

    label(Yk[0], "$M^0$", 0, 4, ha="center", va="bottom")
    label(Yref, "$M_\\mathrm{ref}$", -9, 0, ha="right", va="center")
    label(
        (Yk[1 + stops[0]] + Yref) / 2,
        "$e(M^{k^*})$",
        1,
        -3,
        ha="left",
        va="top",
    )
    ax.grid(False)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_ticks([])
        axis.pane.set_facecolor("white")
        axis.pane.set_edgecolor("#e7e7e7")

    ax = fig.add_subplot(gs[2])
    ax.semilogy(ITERS, err, color=INK, lw=1.2, marker="o", ms=2.5)
    for (_, c, tol, col), i in zip(RULES, stops):
        ax.semilogy(
            ITERS, crit[c], color=col, lw=0.8, ls="--", marker="o", ms=2
        )
        ax.axhline(tol, color=col, lw=0.6, ls=":")
        ax.text(
            ITERS[-1],
            tol * 2,
            f"tol = $10^{{{np.log10(tol):.0f}}}$",
            fontsize=6,
            color=INK2,
            ha="right",
            va="bottom",
        )
        ax.plot(
            ITERS[i],
            err[i],
            "o",
            ms=6,
            color=col,
            mec="white",
            mew=0.8,
            zorder=5,
        )
    i, j = stops
    ax.annotate(
        f"stop at $k^* = {ITERS[i]}$: $e(M^{{k^*}}) = {sci(err[i] / RULES[0][2])}$ tol",
        (ITERS[i], err[i]),
        xytext=(0, 5),
        textcoords="offset points",
        fontsize=6,
        color=INK,
        va="bottom",
    )
    ax.annotate(
        f"stop at $k^* = {ITERS[j]}$:\n$e(M^{{k^*}}) = {sci(err[j] / RULES[1][2])}$ tol",
        (ITERS[j], err[j]),
        # between the two tolerances, where no curve passes after k*
        xytext=(ITERS[j] + 3, 1e-6),
        fontsize=6,
        color=INK,
        va="center",
        ha="left",
        arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.5},
    )
    ax.set_ylim(1e-28, 1e4)
    ax.set_yticks(10.0 ** np.arange(0, -25, -4))
    ax.minorticks_off()
    ax.set_xlabel("iteration $k$")
    ax.set_title("(b) error and criteria", pad=3)
    ax.grid(axis="y", color="#e7e7e7", lw=0.5)

    from matplotlib.lines import Line2D

    handles = [
        Line2D(
            [], [], color=OTHER, marker="o", ms=3, lw=0, label="inputs $X_i$"
        ),
        Line2D(
            [],
            [],
            color=INK2,
            marker="o",
            ms=2,
            lw=0.8,
            label="iterates $M^k$, geodesic steps",
        ),
        Line2D(
            [],
            [],
            color=INK,
            marker="*",
            ms=6,
            lw=0,
            label=r"$M_\mathrm{ref}$ (500 iterations)",
        ),
        Line2D(
            [],
            [],
            color=INK,
            lw=1.2,
            marker="o",
            ms=2.5,
            label=r"error $e(M^k) = d_R(M^k, M_\mathrm{ref})$",
        ),
        Line2D(
            [],
            [],
            color=col_abs,
            lw=0.8,
            ls="--",
            marker="o",
            ms=2,
            label=r"absolute update $\|M^k - M^{k-1}\|_F$",
        ),
        Line2D(
            [],
            [],
            color=col_dist,
            lw=0.8,
            ls="--",
            marker="o",
            ms=2,
            label=r"step length $d_R(M^k, M^{k-1})$",
        ),
    ]
    fig.legend(
        handles=handles,
        ncol=3,
        loc="lower center",
        frameon=False,
        fontsize=6,
        columnspacing=1.5,
        bbox_to_anchor=(0.5, 0.0),
    )
    fig.savefig(out, dpi=300)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", help="PNG file of the figure")
    plot(parser.parse_args().out)


if __name__ == "__main__":
    main()
