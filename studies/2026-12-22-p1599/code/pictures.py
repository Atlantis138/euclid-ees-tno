"""Stack calibrated DECam pixels at fixed 939 offsets without recentering."""

from robust import *
from scipy.ndimage import gaussian_filter

grid = np.arange(-40, 41) * 0.20
xx, yy = np.meshgrid(grid, grid)


def cutout(q, p):
    for path in q.get("files", []):
        with fits.open(W / path) as hd:
            h = hd[1].header
            w = WCS(h).celestial
            jd = (
                Time(hd[0].header["DATE-OBS"]).jd
                + float(hd[0].header["EXPTIME"]) / 172800
            )
            c = q["sky"] if p is None else track(Time([jd], format="jd"), W84)(p)[0]
            x, y = w.all_world2pix(
                c[0] - xx / (3600 * np.cos(np.radians(c[1]))), c[1] + yy / 3600, 0
            )
            x0, y0 = x[40, 40], y[40, 40]
            if min(x0, y0, h["NAXIS1"] - x0, h["NAXIS2"] - y0) < 18:
                continue
            i, j = max(0, int(x0) - 105), max(0, int(y0) - 105)
            a = hd[1].section[j : j + 210, i : i + 210].astype("f")
            a -= np.nanmedian(a)
            sig = np.clip(h.get("FWHM", 4), 3, 9) / 2.355
            raw = a - gf(a, 14)
            filt = gf(a, sig) - gf(a, 14)
            return [
                at(im, [y - j, x - i], order=1, cval=np.nan) / mad(im)
                for im in [raw, filt]
            ]


def stack(z, weight):
    a = np.array(z)
    v = np.nansum(np.clip(a, -4, 4) * weight[:, None, None, None], axis=0) / np.sqrt(
        np.sum(np.isfinite(a) * weight[:, None, None, None] ** 2, axis=0)
    )
    sky = v[:, xx**2 + yy**2 > 9]
    return np.array([(im - np.nanmedian(bg)) / mad(bg) for im, bg in zip(v, sky)])


def summarize(a):
    z = a[1]
    ok = xx**2 + yy**2 < 2.5**2

    def res(p):
        x, y, s, b, h = p
        return (b + h * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s**2)) - z)[ok]

    p = least_squares(
        res,
        [0.0, 0.0, 0.75, 0.0, 2.0],
        bounds=([-1.5, -1.5, 0.25, -4, 0], [1.5, 1.5, 2, 4, 50]),
    ).x
    return dict(fixed=z[40, 40], offset_en=[-p[0], p[1]], sigma=p[2], height=p[4])


def panels(imgs, names, path):
    fig, axes = plt.subplots(
        2,
        len(imgs),
        figsize=(2.55 * len(imgs), 5.45),
        layout="constrained",
        squeeze=False,
    )
    for j, (z, t) in enumerate(zip(imgs, names)):
        for i, im in enumerate(z):
            ax = axes[i, j]
            ax.imshow(
                im,
                extent=[-8.1, 8.1, -8.1, 8.1],
                origin="lower",
                cmap="gray",
                vmin=-2.4,
                vmax=4 if i == 0 else 6,
            )
            ax.plot([0, 0], [2, 3.5], color="darkorange")
            ax.plot([2, 3.5], [0, 0], color="darkorange")
            ax.set_xticks([])
            ax.set_yticks([])
            if i == 0:
                ax.set_title(t, fontsize=11)
            if not j:
                ax.set_ylabel("Direct stack" if not i else "PSF filtered")
    fig.suptitle("DECam   /   16.2 arcsec across, north up, east left")
    fig.savefig(O / (path + ".png"), dpi=130)
    plt.close(fig)


def main():
    syscheck = [
        q for q in load(O / "aux_control.json")["jobs"] if q["ifilter"][0] == "z"
    ]
    control = [a for r in syscheck if (a := cutout(r, None)) is not None]
    ctr = stack(control, np.ones(len(control)))
    print("SE", summarize(ctr), flush=True)
    p = locked()
    rows = load(O / "jobs_old.json") + entries()
    scores = (
        load(O / "other939.json")["decam"]["old"]["values"]
        + load(O / "post.json")["per_frame"]
    )

    def one(pair):
        q, s = pair
        if s is None:
            return
        u = cutout(q, p)
        if u is None:
            return
        return q["dateobs_center"][:10], q["ifilter"][0], s, q["md5sum"], u

    res = [v for v in Pool(3).map(one, zip(rows, scores)) if v]
    groups = [
        ("2013–18", lambda d: d < "2019"),
        ("2022", lambda d: d[:4] == "2022"),
        ("2023", lambda d: d[:4] == "2023"),
        ("2024–25", lambda d: d >= "2024"),
        ("All retained", lambda d: True),
    ]
    panels1 = []
    labels = []
    out = dict(SE106=summarize(ctr))
    for name, test in groups:
        sel = [q for q in res if test(q[0]) and abs(q[2]) <= 4]
        img = stack(
            [q[-1] for q in sel], np.array([settings["weights"][q[1]] for q in sel])
        )
        panels1.append(img)
        labels.append(name + "  (" + str(len(sel)) + ")")
        out[name] = dict(n=len(sel), ids=[r[3] for r in sel], **summarize(img))
        print(name, out[name], flush=True)
    panels(panels1, labels, "seasons")
    rejected = [r for r in res if r[0] == "2023-09-27"]
    panels(
        [ctr] + [r[-1] for r in rejected],
        ["SE106 control"] + ["Sep 27 " + r[1] for r in rejected],
        "rejected",
    )
    dump(O / "season_centers.json", clean(out))


if __name__ == "__main__":
    main()
