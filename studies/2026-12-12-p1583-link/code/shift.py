from pilot import *
from refit import t0, state, g

records = [
    r
    for t, r in sorted(jobs.items())
    if r["OBJECT"] != "P5_color" and (work / (r["md5sum"] + ".npz")).exists()
]
dates = Time([r["mjd"] for r in records], format="mjd")
dyn = list(prepare_dynamics(t0, dates))
dyn[-1] = topocenter(dates, W84)
center = T(dates.mjd)[:, 36]


def track(states):
    return (
        (propagate(np.array(states), t0, dates, dynamics=dyn) - center)
        * np.c_[np.cos(np.radians(center[:, 1])), np.ones(len(center))]
        * 3600
    )


def sample(r):
    d = getmap(r)
    im = d["z"]
    f = work / (r["md5sum"] + ".ls")
    if f.exists():
        h = fits.open(f)[0]
        b = np.squeeze(h.data).astype(float)
        b = np.nan_to_num(b)
        smooth = gaussian_filter(b, 1.4)
        yy, xx = np.indices(im.shape, dtype="f")
        xx = xx * 0.263 - 230
        yy = yy * 0.263 - 230
        grid = np.linspace(-230, 230, 17)
        u, v = np.meshgrid(grid, grid)
        x, y = WCS(h.header).celestial.all_world2pix(
            float(d["ra"]) + u / 3582, float(d["de"]) + v / 3600, 0
        )
        static = map_coordinates(
            smooth,
            [
                map_coordinates(
                    q, [(yy + 230) / 28.75, (xx + 230) / 28.75], order=1, mode="nearest"
                )
                for q in [y, x]
            ],
            order=1,
        )
        static /= mad(smooth)
        im[static > 4] = np.nan
    im[im > 6] = np.nan
    return np.clip((im - np.nanmedian(im)) / mad(im), -4, 4)


if __name__ == "__main__":
    ss = [
        np.concatenate(
            state(
                g["p"][i] + z * g["cov"][i, :, 4] / np.sqrt(g["cov"][i, 4, 4]),
                g["rv"][i],
            )
        )
        for i in [0, 23, 46]
        for z in [-4, 0, 4]
    ]
    a = track(ss)
    print(a[:, 0], a[:, 16], flush=True)
    print(
        track([r["state"] for r in json.load(open("results/joint.json"))[:2]])[:, 0],
        flush=True,
    )
