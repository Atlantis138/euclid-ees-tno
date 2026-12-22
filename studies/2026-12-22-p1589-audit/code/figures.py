"""Compact linkage and photometry diagnostics. Read saved results, no new selection."""

from common import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


def audit(k):
    return load(R / (k + ".json"))


def figure():
    navy = "#14334a"
    green = "#02796d"
    gold = "#c05124"
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": navy,
            "text.color": navy,
            "axes.edgecolor": "#9eacb5",
            "font.size": 10,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.8), layout="constrained")
    ax = axes[0, 0]
    p = [r for r in read("profile") if r["el"][0] > 0]
    a = np.array([r["el"][0] for r in p])
    chi = np.array([r["chi"] - read("fit_link")["chi2"] for r in p])
    ax.plot(a, chi, lw=2.4, c=navy)
    ax.axhline(1, c=green, lw=1, ls="--")
    ax.scatter([56.303], [0], s=35, color=navy, zorder=4, label="Astrometry minimum")
    q = audit("peak")
    ax.scatter(
        [q["el"][0]],
        [q["delta"]],
        marker="*",
        s=100,
        c=gold,
        label="DECam targeting state",
        zorder=4,
    )
    ax.set(
        xlabel="Conditional semimajor axis (au)",
        ylabel="Increase in χ²",
        ylim=(-0.3, 6.0),
        xlim=(40, 130),
        title="A   Astrometry alone allows many orbits",
    )
    ax.legend(frameon=False, loc="upper right")
    ax = axes[0, 1]
    risk = audit("risk")
    v = risk["checks"]
    for j, c in [(0, green), (1, navy), (3, gold)]:
        ax.plot(
            [r["level"] for r in v],
            [r["poisson"][j] for r in v],
            ".-",
            lw=1.8,
            ms=8,
            c=c,
            label=f"{risk['density'][j]} objects / deg²",
        )
    ax.set(
        xscale="log",
        yscale="log",
        ylabel="Chance of ≥1 rate coincidence",
        xlabel="Allowed two-coordinate rate χ²",
        title="B   A looser match admits many more movers",
    )
    ax.axvline(v[0]["level"], lw=1, ls=":", c="0.45")
    ax.set_xticks([v[0]["level"], 1, 6, 25, 60], ["0.298", "1", "6", "25", "60"])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=2))
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax = axes[1, 0]
    d = np.load(R / "surface.npz")
    im = ax.pcolormesh(
        d["s"],
        d["t"],
        np.where(d["valid"], d["score"], np.nan),
        cmap="viridis",
        vmin=-2,
        vmax=7,
        rasterized=True,
        shading="nearest",
    )
    ax.set(
        xlim=(-0.29, 0.29),
        ylim=(-2.1, 2.1),
        xlabel="Radial coordinate s",
        ylabel="Transverse coordinate t",
        title="C   DECam difference score, central detail",
    )
    ax.scatter([0], [0], c="white", marker="+", s=55, label="Nominal")
    ax.scatter(
        [-0.056],
        [0.8],
        facecolors="none",
        edgecolors="white",
        s=125,
        lw=1.5,
        label="Frozen maximum",
    )
    ax.legend(
        frameon=True,
        loc="lower left",
        fontsize=8,
        facecolor="#14334a",
        labelcolor="white",
    )
    fig.colorbar(im, ax=ax, shrink=0.86)
    ax = axes[1, 1]
    x = np.arange(3)
    ref = audit("recover_target")
    test = audit("stamps_target")
    ax.bar(
        x - 0.18,
        ref["best"]["groups"],
        width=0.34,
        color=navy,
        label="Selected using all seasons",
    )
    ax.bar(
        x + 0.18,
        [r["test"] for r in test["leave_season"]],
        width=0.34,
        color=gold,
        label="Predicted by other seasons",
    )
    ax.axhline(3, linestyle="--", lw=1, c="0.4")
    ax.set_xticks(x, ["2022", "2023–Jan 24", "Oct 24–Jan 25"])
    ax.set(
        title="D   Omitted seasons give mixed support",
        ylabel="Standardized score",
        ylim=(0, 6.1),
    )
    ax.legend(frameon=False, fontsize=9, ncol=2)
    fig.suptitle(
        "P1-589   /   Conditional linkage and retrospective DECam test",
        fontsize=16,
        fontweight="bold",
    )
    fig.savefig(R / "audit.png", dpi=160)


if __name__ == "__main__":
    figure()
