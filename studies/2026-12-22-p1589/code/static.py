"""Other-night images at the same sky positions, without temporal subtraction."""

from stack import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def check(label, rows, chips):
    fig, ax = plt.subplots(
        len(rows),
        len(chips),
        figsize=(2.52 * len(chips), 2.58 * len(rows)),
        layout="constrained",
    )
    result = []
    for i, r in enumerate(rows):
        c = r["psf"]["radec"]
        day = int(Time(r["mjd"], format="mjd").isot[8:10])
        g = setup(c, 120, 120, 0.16)
        for j, (d, cc) in enumerate(chips.items()):
            a, t, info = build(g, d, cc)
            b = ax[i, j]
            b.set(xticks=[], yticks=[], xlim=(-6, 6), ylim=(-6, 6))
            if not j:
                b.set_ylabel(f"Oct {day} location")
            if not i:
                b.set_title(f"Image night · Oct {d}")
            z = dict(location=day, image=d, n=0, score=None)
            result.append(z)
            if len(t):
                img = np.nanmean(a, axis=0)
                n = np.isfinite(a[:, 120, 120]).sum()
                z["n"] = n
                if n >= 2:
                    keep = np.isfinite(a[:, 120, 120])
                    img = np.nanmean(a[keep], axis=0)
                    bg = img[np.isfinite(a[keep]).sum(0) >= n * 0.8]
                    noise = mad(bg)
                    if len(bg) > 500 and noise > 0:
                        im = (img - np.nanmedian(bg)) / noise
                        z.update(
                            score=im[120, 120],
                            noise=noise,
                            flux=img[120, 120] - np.nanmedian(bg),
                        )
                        b.imshow(
                            im,
                            cmap="gray",
                            origin="lower",
                            extent=(-19.28, 19.28, -19.28, 19.28),
                            vmin=-3,
                            vmax=10,
                        )
                        b.add_patch(
                            plt.Circle(
                                (0, 0),
                                0.92,
                                fill=False,
                                color="#ed9761" if d == day else "#82ded0",
                            )
                        )
                        b.text(
                            0.03,
                            0.03,
                            f'{n} frames   {z["score"]:+.1f}',
                            transform=b.transAxes,
                            color="white",
                            bbox=dict(facecolor="#0d2335", alpha=0.8, pad=2),
                        )
            if z["score"] is None:
                b.text(0, 0, "No usable stack", ha="center", va="center")
    fig.savefig(O / (label + ".png"), dpi=135)
    dump(O / (label + ".json"), result)
    print(
        label,
        [
            (r["location"], r["image"], r["n"], round(r["score"] or 0, 2))
            for r in result
        ],
        flush=True,
    )


if __name__ == "__main__":
    check(
        "static_control",
        load(O / "control_vet.json"),
        {15: ["044"], 16: ["043"], 17: ["043"]},
    )
    check(
        "static",
        load(O / "hold.json") + load(O / "training.json"),
        {
            14: ["019"],
            15: ["025", "018", "024"],
            16: ["025", "024", "018", "032", "017"],
            17: ["024", "032", "031", "025", "018", "017"],
        },
    )
