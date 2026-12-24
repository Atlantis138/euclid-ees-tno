"""Shared figure style."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
RAMP = ["#84b9f3", "#519ced", "#2370cd", "#0e3d7e"]            # ordered classes, light to dark
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#bdbdbd", "axes.linewidth": 0.8, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7, "axes.axisbelow": True, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
                     "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 2, "figure.facecolor": "white", "savefig.dpi": 200, "savefig.bbox": "tight"})


def ref(ax, y, text, axis="y", **k):
    """Dashed reference line with its name and number at the end."""
    if axis == "y":
        ax.axhline(y, color=INK2, lw=1.2, ls=(0, (5, 3)), zorder=1.5)
        ax.annotate(text, (1, y), xycoords=("axes fraction", "data"), xytext=(-2, 3), textcoords="offset points", ha="right", va="bottom", fontsize=7.5, color=INK2, **k)
    else:
        ax.axvline(y, color=INK2, lw=1.2, ls=(0, (5, 3)), zorder=1.5)
        ax.annotate(text, (y, 1), xycoords=("data", "axes fraction"), xytext=(3, -2), textcoords="offset points", ha="left", va="top", fontsize=7.5, color=INK2, **k)


def err(ax, x, y, s, color, label=None, ms=6, z=3, lw=1.4, **k):
    ax.errorbar(x, y, yerr=s, fmt="o", color=color, ms=ms, mec="white", mew=1.0, elinewidth=lw, capsize=0, label=label, zorder=z, **k)
