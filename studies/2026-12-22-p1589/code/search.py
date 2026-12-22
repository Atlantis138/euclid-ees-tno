from stack import *
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree

# 15th CCD, 16th and 17th CCD mosaics
tiles = {
    "central": ("025", "024 025", "024 032", [-2.3, -1.08]),
    "east": ("024", "024 032", "031 032", [-2.2, -1.04]),
    "south": ("018", "018 017 024 025", "017 018 024 025", [-2.5, -1.16]),
    "west": ("013", "018 025", "017 018 024 025", [-2.7, -1.25]),
    "test": ("044", "043", "043", [-3.49, -1.93]),
}


def plan(tile):
    *ccd, speed = tiles[tile]
    center = np.array(
        next(r["center"] for r in load(O / "layout.json") if r["ccd"] == ccd[0])
    )
    if tile == "test":
        center = np.array([10.1426, 6.4171])
    for i, cc in enumerate(ccd):
        extra = [0, 78, 150][i]
        c = center + np.array(speed) * 24 * i / scale(center)
        g = setup(
            c,
            round(((65 if tile == "test" else 360) + extra) / 0.25),
            round(((65 if tile == "test" else 180) + extra) / 0.25),
            0.25,
        )
        yield i + 15, cc.split(), g


def prep(tile):
    for day, cc, g in plan(tile):
        key = tile + str(day)
        if (W / (key + ".npy")).exists():
            continue
        for v in anchors(True, day):
            for c in cc:
                if c in v["ccds"] and not filename(v, c).exists():
                    raise FileNotFoundError(filename(v, c))
        a, t, info = build(g, day, cc)
        print(key, a.shape, t.mean(), flush=True)
        dump(
            O / (key + ".json"),
            dict(centroid=g[0], grid=[len(g[1]), len(g[2]), 0.25], mjd=t, frames=info),
        )
        np.save(W / (key + ".npy"), difference(a))
        del a


def read(tile):
    gs = []
    ts = []
    arrays = []
    for day, cc, g in plan(tile):
        key = tile + str(day)
        gs.append(g)
        ts.append(np.array(load(O / (key + ".json"))["mjd"]))
        arrays.append(np.load(W / (key + ".npy"), mmap_mode="r"))
    return gs, ts, arrays


def motions(tile, gs, ts):
    tm = np.array([t.mean() for t in ts])
    if tile == "test":
        k = load(O / "308933.json")
        pred = CubicSpline(k["mjd"], k["sky"])(tm)[None]
        return pred, np.zeros((1, 6))
    m = np.load(W / "motion.npz")
    pred = CubicSpline(m["dates"], m["sky"], axis=1)(tm)
    # Allow an extra 420 arcsec in both axes for uncertainty in transverse motion.
    dx = abs((pred[:, 0] - gs[0][0]) * scale(gs[0][0]))
    valid = (dx < [780, 600]).all(axis=1)
    return pred[valid], m["p"][valid]


def sweep(tile):
    gs, ts, arrays = read(tile)
    pred, pars = motions(tile, gs, ts)
    c = gs[0][0]
    shift = (pred - pred[:, :1]) * scale(c)
    _, indices = np.unique(np.round(shift[:, 2] / 0.20), axis=0, return_index=True)
    shift = shift[indices]
    pars = pars[indices]
    pred = pred[indices]
    tm = np.array([t.mean() for t in ts])
    print(tile, len(shift), "motions", flush=True)
    out = []
    for angle in [0] + cfg["control_angles_deg"]:
        theta = np.deg2rad(angle)
        rot = np.array(
            [[np.cos(theta), np.sin(theta)], [-np.sin(theta), np.cos(theta)]]
        )
        v = np.array(tiles[tile][-1]) @ rot
        maps = []
        noise = []
        for a, t in zip(arrays, ts):
            z, s = stack(a, (t - t.mean())[:, None] * 24 * v / 0.25, 5)
            maps.append(z)
            noise.append(s)
        first = np.nan_to_num(maps[0], nan=-100)
        iy, ix = np.where((first >= 3) & (first == maximum_filter(first, 5)))
        points = np.c_[ix, iy]
        sky = skyxy(gs[0], points)
        values = [np.broadcast_to(first[iy, ix][:, None], (len(ix), len(shift)))]
        for k in [1, 2]:
            pix = (
                xy(gs[k], sky)[:, None, :]
                + (shift[:, k] @ rot / scale(c)) * scale(gs[k][0]) / 0.25
            )
            values.append(sample(maps[k], pix))
        vals = np.stack(values, axis=-1)
        joint = vals.sum(2) / np.sqrt(3)
        score = vals.min(2)
        second = np.sort(vals, axis=2)[:, :, 1]
        eligible = (second >= 4) & (joint >= 7)
        stat = np.where(eligible, score, -100)
        # Report best template at each peak and keep distinct spatial maxima.
        rank = np.nanmax(stat, axis=1)
        ii = np.argsort(-rank)
        rows = []
        for i in ii:
            if rank[i] <= -100:
                break
            j = stat[i].argmax()
            rows.append(
                dict(
                    sky=sky[i],
                    initial=pars[j],
                    path=sky[i] + shift[j] @ rot / scale(c),
                    scores=vals[i, j],
                    joint=joint[i, j],
                    minimum=score[i, j],
                    offset=(sky[i] - pred[j, 0]) * scale(c),
                )
            )
            if len(rows) >= max(15, int((rank >= 3).sum())):
                break
        out.append(
            dict(
                angle=angle,
                vel=v,
                noise=noise,
                peaks=len(points),
                templates=len(shift),
                evaluated=int(np.isfinite(score).sum()),
                qualifying_peaks=int((rank >= 3).sum()),
                leads=rows,
            )
        )
        print(angle, len(points), out[-1]["qualifying_peaks"], rows[:1], flush=True)
        dump(O / ("scan_" + tile + ".json"), dict(utc_mjd=tm, tests=out))


if __name__ == "__main__":
    if cmd[0] == "prep":
        prep(cmd[1])
    else:
        sweep(cmd[1])
