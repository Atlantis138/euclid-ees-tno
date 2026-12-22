"""Plots with locked centers. No trial selection from images."""

from plane import *
from forced import X, Y, mad, plot
from matplotlib.colors import Normalize
import matplotlib as mpl

blue = "#0f6173"
orange = "#c64b2f"
dark = "#162d3e"
mpl.rcParams.update(
    {
        "text.color": dark,
        "axes.labelcolor": dark,
        "axes.titleweight": "semibold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.edgecolor": "#718491",
        "xtick.color": dark,
        "ytick.color": dark,
    }
)


def savefig(fig, key):
    fig.savefig(R / (key + ".png"), dpi=155, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def stamp(ax, im, title, lim=6):
    ax.imshow(
        im, origin="lower", cmap="gray", interpolation="nearest", vmin=-2.5, vmax=lim
    )
    ax.plot([18] * 2, [23, 29], color="#ffbf42", lw=1.8)
    ax.plot([7, 13], [18] * 2, color="#ffbf42", lw=1.8)
    ax.set(xticks=[], yticks=[], title=title)
    for sp in ax.spines.values():
        sp.set_visible(False)


def seasons():
    stats = load(R / "stats_prior.json")
    fig, axs = plt.subplots(2, 5, figsize=(13.4, 5.8), layout="constrained")
    for col, (k, t) in enumerate(
        [
            ("old", "2013–18"),
            ("2022", "2022"),
            ("2023", "2023"),
            ("2024", "2024–25"),
            ("base", "Combined"),
        ]
    ):
        for j, kind in enumerate(["raw", "diff"]):
            q = stats[kind][k]
            im = np.load(W / ("prior" + kind + k + ".npy"))
            stamp(axs[j, col], im, t + "   /   %.2f" % q["score"], 8)
            if col == 0:
                axs[j, col].set_ylabel(
                    "Direct" if not j else "Difference", fontweight="bold"
                )
            if j:
                axs[j, col].set_xlabel(f"{q['n']} frames   ·   {q['ndays']} dates")
    fig.suptitle(
        "DECam    /    Retrospective fixed-track stacks     ·     9.25″ across, north up and east left",
        fontweight="bold",
        fontsize=14,
    )
    savefig(fig, "seasons")


def hsc():
    fig, axs = plt.subplots(2, 4, figsize=(11.8, 6.1), layout="constrained")
    labels = [
        ("Aug", "direct", "all", "2017 Aug   ·   R₂"),
        ("Nov18", "direct", "all", "2018 Nov   ·   g"),
        ("Oct", "difference", "early", "2019 Oct   ·   early"),
        ("Oct", "difference", "late", "2019 Oct   ·   late"),
        ("Oct", "opposite", "early", "At early sky, later"),
        ("Oct", "opposite", "late", "At late sky, earlier"),
        ("Nov", "difference", "early", "2019 Nov   ·   early"),
        ("Nov", "difference", "late", "2019 Nov   ·   late"),
    ]
    for ax, (k, s, part, title) in zip(axs.flat, labels):
        v = load(R / ("sub_" + k + ".json"))[s][part]
        data = np.load(W / ("sub_" + k + ".npz"))[s + "_" + part]
        stamp(ax, data, title)
        ax.set_xlabel("n = %d    /    score %.2f" % (v["n"], v["score"]))
    fig.suptitle(
        "Subaru HSC    /    Retained track at the actual visit times    ·    9.25″ across",
        fontsize=14,
        fontweight="bold",
    )
    savefig(fig, "subaru")


def newframes():
    q = load(R / "outlier.json")
    fig, axs = plt.subplots(2, 4, figsize=(11.3, 5.9), layout="constrained")
    for j, k in enumerate(["direct", "difference"]):
        for i, (s, name) in enumerate(
            [
                ("all", "Original"),
                ("noEdge", "Edge omitted"),
                ("long", "60 s or longer"),
            ]
        ):
            rec = q[k][s]
            a = np.load(W / (k + s + ".npy"))
            stamp(
                axs[j, i],
                (a - rec["median"]) / rec["sd"],
                name + "   /   %.2f" % rec["score"],
            )
            axs[j, i].set_xlabel(f"{rec['n']} frames")
        axs[j, 0].set_ylabel(k.title(), weight="bold")
    r = next(r for r in load(R / "refs_new.json") if r["expnum"] == 271484)
    a = fits.getdata(W / r["f"], 1)
    b = fits.getdata(W / "supplement/edge.fits", 1)
    for j, img in enumerate([a, b]):
        crop = img[638:681, -43:]
        ax = axs[j, 3]
        if j:
            ax.imshow(crop, origin="lower", cmap="cividis", vmin=0, vmax=1)
        else:
            ax.imshow(
                (crop - np.nanmedian(crop)) / mad(crop),
                origin="lower",
                cmap="gray",
                vmin=-3,
                vmax=5,
            )
        ax.set(
            xticks=[],
            yticks=[],
            title=["271484   /   S10", "Quality mask"][j],
            xlabel=["Detector coordinates", "Yellow pixels flagged"][j],
        )
        ax.plot([37, 42], [21, 21], color="#dc422e", linewidth=2)
        ax.scatter(
            [41.74], [21.33], marker="o", edgecolors="#dc422e", facecolors="none", s=100
        )
    fig.suptitle(
        "Unused DECam exposures    /    One 15 s z response lies on a flagged edge",
        weight="bold",
        fontsize=14,
    )
    savefig(fig, "unused")


def chart():
    d, x, y, ok = mesh()
    rec = load(R / "joint.json")["joint"]
    recent = load(R / "plane_result.json")["peaks"][0]
    val = np.load(W / "rank_joint.npy")
    z = np.full(ok.shape, np.nan)
    z[ok] = np.where(np.isfinite(val), val, np.nan)
    fig, axs = plt.subplots(2, 2, figsize=(10.6, 7.25), layout="constrained")
    ax = axs[0, 0]
    a = ax.imshow(
        z.T,
        extent=[-rad, rad, -rad, rad],
        cmap="viridis",
        vmin=-2,
        vmax=5,
        origin="lower",
        aspect="auto",
        interpolation="nearest",
    )
    ax.scatter(*rec["z"], s=110, facecolors="none", edgecolors=orange, lw=2)
    fig.colorbar(a, ax=ax, label="Clipped score", pad=0.02)
    ax.set(
        title="A    Full grid without 2017",
        xlabel="Range coordinate",
        ylabel="Conditional radial-speed coordinate",
    )
    ax = axs[0, 1]
    ax.imshow(
        z.T,
        extent=[
            x[0] - (x[1] - x[0]) / 2,
            x[-1] + (x[1] - x[0]) / 2,
            y[0] - (y[1] - y[0]) / 2,
            y[-1] + (y[1] - y[0]) / 2,
        ],
        cmap="viridis",
        vmin=0,
        vmax=8,
        origin="lower",
        aspect="auto",
        interpolation="nearest",
    )
    ax.set(
        xlim=(-0.592, -0.51),
        ylim=(-0.755, -0.5),
        title="B    Joint maximum and recent-only maximum",
        xlabel="Range coordinate",
        ylabel="Conditional radial-speed coordinate",
    )
    for v, col, m, l in [
        (rec, "white", "o", "Joint"),
        (recent, "#ff786e", "D", "Recent only"),
    ]:
        ax.scatter(
            *v["z"], s=102, edgecolors=col, facecolors="none", lw=1.7, marker=m, label=l
        )
    ax.legend(loc="upper left", framealpha=0.8, facecolor=dark, labelcolor="white")
    ax = axs[1, 0]
    ax.hist(rec["peaks"], bins=28, color=blue)
    ax.axvline(rec["score"], lw=2.2, color=orange)
    ax.text(
        rec["score"] - 0.05,
        ax.get_ylim()[1] * 0.78,
        "Joint   %.2f" % rec["score"],
        ha="right",
        color=orange,
        weight="bold",
    )
    ax.set(
        title="C    Maxima after 500 date-sign randomizations",
        xlabel="Maximum score over the full search",
        ylabel="Count",
    )
    ax = axs[1, 1]
    st = load(R / "stability.json")
    for k, col, l in [
        ("boot", blue, "Date bootstrap"),
        ("jack", orange, "Delete one date"),
    ]:
        v = np.sort(st[k]["miss"])
        ax.step(
            v, np.arange(1, len(v) + 1) / len(v), where="post", color=col, lw=2, label=l
        )
    ax.set(
        xscale="log",
        xlim=(0.05, 400),
        ylim=(0, 1.06),
        title="D    Stability of the prediction for August 2017",
        xlabel="Miss from Subaru centroid (arcsec)",
        ylabel="Cumulative fraction",
    )
    ax.axvline(1, color="#899da2", ls="--", lw=0.8)
    ax.legend(frameon=False, loc="lower right")
    fig.suptitle(
        "P1-599    /    Two-dimensional orbit search without the 2017 data",
        weight="bold",
        fontsize=14,
    )
    savefig(fig, "grid")


if __name__ == "__main__":
    seasons()
    hsc()
    newframes()
    chart()
    plot("ctrl_direct", "SE106   /   DECam")
    plot("ctrl_difference", "SE106   /   difference")
