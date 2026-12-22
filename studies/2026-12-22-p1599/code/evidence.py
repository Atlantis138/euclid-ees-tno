"""Astrometry, orbit sanity checks and an overview of what was actually searched."""

from orbits import *
import csv


def data():
    obs = load(O / "photT+0.json")[69]["psf"][:2]
    hs = [(q["mjd"], q["pos"], "Oct block " + str(j + 1)) for j, q in enumerate(obs)]
    z = load(O / "coincidence.json")[0]
    hs.insert(0, (z["mjd"], z["fit"]["pos"], "Aug provisional"))
    models = load(O / "orbits.json")
    checks = []
    for label in ["2019_None_0.08", "2017_None_0.08"]:
        r = models[label]
        p = np.array(r["p"])
        idx = 0 if label.startswith("2017") else 1
        dates = Time([h[0] for h in hs[idx:]], format="mjd")
        direct = predict([p], dates)[0]
        fast = np.array([track(Time([d], format="mjd"))(p)[0] for d in dates.mjd])
        delta = residual(direct, fast)
        checks.append(dict(model=label, integrator_arcsec=delta))
        assert abs(delta).max() < 0.0001
        with open(O / ("residuals" + label[:4] + ".csv"), "w") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                "source time_utc ra_deg dec_deg marginal_sigma_arcsec east_CminusO north_CminusO".split()
            )
            for (d, q, tag), e in zip(
                hs[idx:], residual(direct, np.array([h[1] for h in hs[idx:]]))
            ):
                w.writerow(["T09 " + tag, Time(d, format="mjd").isot, *q, 0.08, *e])
            for j, (pt, e) in enumerate(zip(pts, modern(p[:5], p[5] / K) - y)):
                w.writerow(
                    [
                        "Euclid " + pt["obs"],
                        Time(pt["jd"], format="jd").isot,
                        pt["ra"],
                        pt["dec"],
                        np.sqrt(cov[j, j]),
                        *e,
                    ]
                )
    dump(O / "integration.json", checks)


def overview():
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8), layout="constrained")
    ax = axes[0, 0]
    g = load(O / "family.json")["grid"]
    x = np.array([r["p"] for r in g])
    chi = np.array([r["chi2"] for r in g])
    sc = ax.scatter(
        x[:, 4], x[:, 5], c=chi - chi.min(), s=6, cmap="viridis_r", vmin=0, vmax=25
    )
    fig.colorbar(sc, ax=ax, label="VIS Δχ²")
    ax.axvline(41.112, color="#e85d35", lw=1.8, label="Conditional P5 range")
    ax.set(
        xlabel="Range at Euclid (au)",
        ylabel="Line-of-sight component (km/s)",
        title="Bound short-arc profile grid",
    )
    ax.legend(fontsize=8)
    ax = axes[0, 1]
    for i in range(-4, 5):
        z = load(O / ("T%+02d.json" % i))
        poly = np.array(z["rows"][0]["corners"])
        ax.fill(*poly.T, alpha=0.28, edgecolor="#007884", facecolor="#48afbc")
    loc = np.array([r["pos"] for r in load(O / "centers.json") if r["day"] == 58758])
    ax.plot(*loc.T, c="#235775", label="Conditional P5 family", lw=1)
    r = load(O / "searchT+0.json")["trials"]["0"]["leads"][69]
    ax.scatter(
        *r["sky"], marker="*", color="#da542f", s=125, label="October lead", zorder=5
    )
    ax.invert_xaxis()
    ax.set(
        xlabel="RA (deg)",
        ylabel="Dec (deg)",
        title="October 2 request footprints at 08:53 UTC",
    )
    ax.legend(fontsize=8)
    ax = axes[1, 0]
    angles = [0] + cfg["control_angles_deg"]
    q = load(O / "scorecard.json")["tiles"]
    for i, angle in enumerate(angles):
        a = [
            v["rank"]
            for z in q
            for v in load(O / ("null" + z["key"] + ".json"))
            if v["angle"] == angle
        ]
        line = np.sort(a)
        ax.step(
            line,
            np.arange(len(a), 0, -1),
            color="#007884" if i == 0 else "#aab6be",
            lw=2.2 if i == 0 else 1,
            where="post",
            label=("Search" if i == 0 else "Rotations" if i == 1 else None),
            zorder=10 - i,
        )
    ax.axvline(r["rank"], color="#da542f", label="October lead", lw=1.8)
    ax.set(
        xlabel="Weaker block score",
        ylabel="Peaks at or above score",
        yscale="log",
        title="Raw scores retain bright stationary artefacts",
    )
    ax.legend(fontsize=8)
    ax = axes[1, 1]
    old = load(O / "profile.json")
    new = load(O / "region17.json")
    for rows, label, col in [
        (old, "Oct 2019 + VIS", "#007884"),
        (new, "Add provisional 2017 point", "#6c5295"),
    ]:
        ax.plot(
            [
                r["el"][0] if "el" in r else elements(physical(r["p"]), t0)[0]
                for r in rows
            ],
            [r["chi2"] - rows[43]["chi2"] for r in rows],
            color=col,
            label=label,
            lw=2,
        )
    ax.set(
        xlabel="Heliocentric semimajor axis (au)",
        ylabel="Δχ² along distance profile",
        title="Conditional fits, P5 excluded",
    )
    ax.legend(fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=0.17)
    fig.suptitle(
        "P1-599   /   Search coverage and conditional orbit families", fontsize=15
    )
    fig.savefig(O / "survey.png", dpi=145)


if __name__ == "__main__":
    data()
    overview()
