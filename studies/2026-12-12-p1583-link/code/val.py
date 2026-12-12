from shift import *

a = sorted(
    {
        r["dateobs_center"]: r
        for r in json.load(open("results/extra.json"))
        if (work / (r["md5sum"] + ".npz")).exists()
    }.values(),
    key=lambda r: r["mjd"],
)
t = Time([r["mjd"] for r in a] + [60309.064210046], format="mjd")
d = list(prepare_dynamics(t0, t))
d[-1] = topocenter(t, W84)
pr = propagate(
    np.array(
        [g["s"][23]] + [r["state"] for r in json.load(open("results/joint.json"))[:2]]
    ),
    t0,
    t,
    dynamics=d,
)
rng = np.random.default_rng(583)
off = rng.uniform(-39, 39, (2, 3001))
off[:, 0] = 0
for i in range(3):
    scores = {}
    for j, r in enumerate(a):
        p5 = r["OBJECT"] == "P5_color"
        if p5 and i != 0:
            continue
        im = getmap(r)
        pos = pr[i, j]
        if p5:
            pos = pos - pr[i, -1] + [12.832268965274631, 5.751503548539299]
        dx, dy = (pos - [im["ra"], im["de"]]) * [3582, 3600]
        z = map_coordinates(
            im["z"],
            [(im["m"] + dy + off[1]) / 0.263, (im["m"] + dx + off[0]) / 0.263],
            order=1,
            cval=np.nan,
        )
        label = r["ifilter"][0] if p5 else r["caldat"]
        scores.setdefault(label, []).append(z)
    for label, S in scores.items():
        S = np.array(S)

        def score(s):
            if not len(s):
                return None
            a = np.nanmean(s, 0)
            a[np.isfinite(s).sum(0) < len(s) * 0.6] = np.nan
            return round(float((a[0] - np.nanmedian(a)) / mad(a)), 2)

        print(
            i,
            label,
            len(S),
            np.round(S[:, 0], 2),
            score(S),
            score(S[::2]),
            score(S[1::2]),
        )
