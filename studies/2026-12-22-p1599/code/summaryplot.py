from base import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

dedup = load(O / "retaining_v1.json")
r = dedup["joint"]
s = dedup["stress"]
old = load(O / "oldscan.json")
grid = np.array(load(O / "post.json")["grid"])
idx = r["best"]
fig = plt.figure(figsize=(11, 7.8), layout="constrained")
g = fig.add_gridspec(2, 2, height_ratios=[1.6, 1])
axes = g[0, :].subgridspec(3, 1, hspace=0.01)
for i, (lab, arr, c) in enumerate(
    [
        ("2022–25    |    97 exposures at the locked point", r["all"], "#1e6a8a"),
        ("2013–18    |    22 after trimming", old["alltrim"]["curve"], "#2c876b"),
        (
            "Earlier set without 2017    |    13 after trimming",
            old["without2017trim"]["curve"],
            "#6f5694",
        ),
    ]
):
    ax = fig.add_subplot(axes[i])
    ax.plot(grid, np.array(arr, dtype=float), lw=0.95, color=c)
    ax.axvline(grid[idx], lw=1.1, color="#c65223", ls="--")
    ax.scatter([grid[idx]], [arr[idx]], zorder=6, color="#c65223", s=21)
    ax.text(
        0.015,
        0.87,
        lab,
        transform=ax.transAxes,
        fontsize=10,
        va="top",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.92},
    )
    ax.set(xlim=(-3.44, 3.44), ylim=(-4, 8), ylabel="Score")
    ax.set_yticks([0, 3, 6])
    ax.grid(axis="y", alpha=0.2)
    if i < 2:
        ax.set_xticks([])
    else:
        ax.set_xlabel("Range profile coordinate s with provisional 2017 constraint")
ax = fig.add_subplot(g[1, 0])
ax.hist(r["maxima"][1:], bins=28, color="#669cb2")
ax.axvline(r["score"], color="#c65223", lw=2, label="Selected maximum")
ax.legend(fontsize=9)
ax.set(
    xlabel="Full-profile maximum",
    ylabel="Count",
    title="500 displaced 2022–25 profiles",
)
a = fig.add_subplot(g[1, 1])
sel = [
    ("Nominal", r["score"]),
    ("Remove Sep 27", s["date_removed"]["score"]),
    ("Clip at 2", s["cap2"]["score"]),
    ("Median", s["median"]["score"]),
    ("Sign", s["sign"]["score"]),
]
a.barh(range(5), [v for _, v in sel], color="#367a75", height=0.63)
a.set_yticks(range(5), [k for k, _ in sel])
a.axvline(7, ls="--", color="#c65223")
a.invert_yaxis()
a.set(
    xlabel="Score at the selected point",
    xlim=(0, 7.5),
    title="Retrospective sensitivity checks",
)
fig.suptitle(
    "P1-599    /    Retrospective evidence along the selected family", fontsize=14
)
fig.savefig(O / "profiles.png", dpi=145)
