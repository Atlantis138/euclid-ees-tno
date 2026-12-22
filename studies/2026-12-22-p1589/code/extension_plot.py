"""Show negative and positive scans on the same coordinate, leaving coverage gaps open."""

from base import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axs = plt.subplots(4, 1, figsize=(11, 8), sharex=True, layout="constrained")
for ax, tag, title in zip(
    axs,
    ["old", "recent", "validation", "late"],
    [
        "2014–18 · split before 2017",
        "2022–Jan 2024 · split before 2023",
        "Oct 2024–Jan 2025 · chronological halves",
        "June 2025 · four short exposures, diagnostic only",
    ],
):
    r = load(O / ("extension_" + tag + ".json"))
    ax.set_title(title, loc="left", fontsize=11, color="#14344d")
    ax.axhline(0, lw=0.6, color="gray")
    ax.axvline(0, ls=":", lw=1, color="gray")
    if "grid" in r:
        for key, label, color, width in [
            ("A", "Earlier", "#728bbe", 0.7),
            ("B", "Later", "#bd7b47", 0.7),
            ("all", "Joint", "#0a5c53", 1.4),
            ("scores", "Available", "#0a5c53", 1.2),
        ]:
            if key in r:
                data = np.asarray(r[key], float)
                data[data == -999] = np.nan
                ax.plot(r["grid"], data, color=color, lw=width, label=label)
        if tag != "late":
            ax.axhline(
                4 if tag == "validation" else 7, color="#a74430", ls="--", lw=0.85
            )
            ax.set_ylim(min(-5, ax.get_ylim()[0]), max(8, ax.get_ylim()[1]))
            if tag == "validation":
                ax.scatter(
                    r["best"]["s"], r["best"]["score"][0], color="#a74430", zorder=4
                )
        if tag == "recent":
            ax.legend(frameon=False, loc="upper left", ncol=3, fontsize=9)
    else:
        ax.text(0.5, 0.55, "Insufficient coverage", transform=ax.transAxes, ha="center")
    ax.spines[["right", "top"]].set_visible(False)
    ax.set_ylabel("Score")
axs[-1].set(xlim=(-3.45, 3.45), xlabel="Profile coordinate s   ·   0 = HSC + VIS orbit")
fig.savefig(O / "extension.png", dpi=155)
