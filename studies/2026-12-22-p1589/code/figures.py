"""Summarize coverage, conditional orbit uncertainty and blind residuals."""

from base import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse
from matplotlib.path import Path as Poly
from collections import Counter
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.stats import chi2
from astropy.time import Time

color = "#09695e"
red = "#bc4826"
ink = "#19334a"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 10,
    }
)
f = load(O / "family.json")
g = f["grid"]
r = load(O / "fit_link.json")
train = load(O / "training.json")
h = load(O / "hold.json")[0]
p = load(O / "prediction.json")
prof = load(O / "profile.json")
grid = np.array([z["s"] for z in prof])
chi = CubicSpline(grid, [z["chi"] - r["chi2"] for z in prof])
els = CubicSpline(grid, np.array([z["el"] for z in prof]))
fitp = CubicSpline(grid, np.array([z["p"] for z in prof]))


def bounds(level):
    s1, s2 = [brentq(lambda x: chi(x) - level, *b) for b in [(-3.44, 0), (0, 3.44)]]
    ss = np.linspace(s1, s2, 2001)
    a = els(ss)
    return dict(
        s=[s1, s2], el_min=a.min(0), el_max=a.max(0), p_limits=fitp([s1, s2])[:, 4:]
    )


def plot():
    fig, axis = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    ax, bx, cx, dx = axis.flat
    sel = [z for z in g if z["p"][4] >= 30]
    x, y = np.array([z["sky"][1] for z in sel]).T
    d = np.array([z["p"][4] for z in sel])
    pts = ax.scatter(x, y, c=d, cmap="viridis", s=5, alpha=0.85)
    fig.colorbar(pts, ax=ax, label="Trial range (au)", shrink=0.8)
    for t in ["central", "east", "west", "south"]:
        corners = load(O / (t + "15.json"))["frames"][0]["corners"]
        ax.add_patch(Polygon(corners, color=ink, fill=False))
    ax.scatter(
        *train[0]["psf"]["radec"],
        marker="*",
        s=150,
        color=red,
        edgecolor="white",
        label="Selected motion"
    )
    ax.set(
        title="A    Bound profile and 15 October fields",
        xlabel="ICRF right ascension (deg)",
        ylabel="Declination (deg)",
        xlim=(11.2, 9.8),
        ylim=(5.6, 6.6),
    )
    ax.legend(frameon=False)
    ax.text(
        0.02, 0.95, "Profile centres, truncated view", va="top", transform=ax.transAxes
    )

    def ellipse(mat, factor, ls, col, label):
        wt, V = np.linalg.eigh(mat)
        bx.add_patch(
            Ellipse(
                (0, 0),
                *(2 * factor * np.sqrt(wt)),
                angle=np.degrees(np.arctan2(V[1, 0], V[0, 0])),
                edgecolor=col,
                fill=False,
                lw=1.6,
                ls=ls,
                label=label
            )
        )

    S = np.array(p["covariance_en"][0])
    ellipse(S + np.eye(2) * 0.25**2, 3.44, "-", ink, "Frozen 3.44σ + floor")
    ellipse(S, 1, "--", color, "Formal 1σ")
    bx.scatter(0, 0, c=ink, marker="+", s=90)
    bx.scatter(*h["psf"]["params"][:2], c=red, s=30, label="Measured")
    bx.set(
        title="B    Withheld 14 October prediction",
        aspect="equal",
        xlim=(1.06, -1.06),
        ylim=(-1.06, 1.06),
        xlabel="East offset (arcsec)",
        ylabel="North offset (arcsec)",
    )
    bx.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    cx.hist(h["scores"][0]["controls"], bins=55, color=color, alpha=0.8)
    cx.axvline(h["scores"][0]["z"], color=red, lw=2, label="Fixed score")
    cx.set(
        title="C    500 displaced tracks on 14 October",
        xlabel="Empirical score",
        ylabel="Count",
        yscale="log",
        ylim=(0.7, 300),
    )
    cx.legend(frameon=False)
    ss = np.linspace(-3.1, 2.45, 500)
    a = els(ss)
    dx.plot(a[:, 0], chi(ss), color=color, lw=2)
    dx.scatter(r["elements"][0], 0, c=red, zorder=5)
    for k in [1, 4]:
        dx.axhline(k, ls=":", c=ink, lw=0.9)
    dx.set(
        title="D    Semimajor axis remains uncertain",
        xlim=(40, 155),
        ylim=(-0.3, 7),
        xlabel="Heliocentric semimajor axis (au)",
        ylabel="Profile Δχ²",
    )
    fig.savefig(O / "diagnostics.png", dpi=145)


def summarize():
    keys = ["central", "east", "west", "south"]
    g0 = [z for z in g]
    mask = np.zeros((len(g0), 3), bool)
    summary = {}
    for tile in keys:
        scans = load(O / ("scan_" + tile + ".json"))["tests"]
        summary[tile] = [
            dict(
                angle=j["angle"],
                n=j["qualifying_peaks"],
                max=j["leads"][0]["minimum"] if j["leads"] else None,
                evaluated=j["evaluated"],
                templates=j["templates"],
            )
            for j in scans
        ]
        for i in range(3):
            frames = load(O / (tile + str(15 + i) + ".json"))["frames"]
            for row in frames:
                if row["mjd"] - min(a["mjd"] for a in frames) > 0.0003:
                    continue
                q = [
                    np.array(z["sky"][i + 1])
                    + np.array(z["rate"])
                    * ((row["mjd"] - 59138 - 11 / 24 + 1 - i) * 24)
                    / [3579, 3600]
                    for z in g0
                ]
                mask[:, i] |= Poly(row["corners"]).contains_points(q)
    both = mask.all(1)
    sel = np.array([z["p"][4] for z in g0])
    final = load(O / "sensitivity.json")
    static = load(O / "audit.json")["static"]
    epochs = [h] + train
    return dict(
        coverage=dict(
            grid=len(g0),
            all3=int(both.sum()),
            range=[sel[both].min(), sel[both].max()],
            p5_total=int((sel == 50.65).sum()),
            p5_hits=int(((sel == 50.65) & both).sum()),
        ),
        tiles=summary,
        profile1=bounds(1),
        profile4=bounds(4),
        chi_lower=chi2.cdf(r["chi2"], r["dof"]),
        span_years=(60309.483458523 - h["mjd"]) / 365.25,
        total_seconds=sum(sum(m["exp"] for m in row["frames"]) for row in epochs),
        p5_separation=np.linalg.norm(r["p5_res"]),
        n_hold_positive=h["scores"][0]["positive"],
        nominal_offset=np.linalg.norm(
            (
                np.array(
                    next(q for q in g if q["p"][4] == 50.65 and q["p"][5] == 0)["sky"][
                        2
                    ]
                )
                - [10.697, 6.225]
            )
            * [3579, 3600]
        ),
        refit_range=[
            min(q["elements"][0] for q in final.values()),
            max(q["elements"][0] for q in final.values()),
        ],
    )


if __name__ == "__main__":
    plot()
    dump(O / "summary.json", summarize())
