"""Sensitivity at matched sub-pixel positions. Rerun filtering on real subregions."""

from hold import *


def test_injection(line=False):
    f = load(O / "windowNOV.json")
    info = f["info"]
    center = np.array(f["center"])
    delta = np.array(f["delta"])
    norm = np.array(f["norm"])
    gr = groups(info)
    vec = np.array(load(O / "prediction.json")["noP5"][0]["vec"])
    xy = np.array(
        [[u, v] for u in (-13, -8, -3, 2, 7, 12) for v in (-40, -20, 0, 20, 40)]
    )
    if line:
        xy = np.array([[0, x] for x in [-48, -24, 0, 24, 48]])
    else:
        xy = xy + np.random.default_rng(cfg["seed"]).uniform(-0.6, 0.6, xy.shape)
    points = center + (xy @ vec.T) * [-1 / pix, 1 / pix]
    obs = np.full((len(info), 901, 901), np.nan, "f")
    x0, y0 = np.rint(center).astype(int) - 450
    with tarfile.open(W / "warp/NOV.tar") as tar:
        ids = [q["id"] for q in info]
        for m in tar:
            if m.name[-11:-5] not in ids:
                continue
            j = ids.index(m.name[-11:-5])
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as hd:
                sl = np.s_[y0 : y0 + 901, x0 : x0 + 901]
                image = hd[1].data[sl]
                var = hd[3].data[sl]
                ok = (hd[2].data[sl] & 6047 == 0) & np.isfinite(var) & (var > 0)
                obs[j] = np.where(ok, image, np.nan)
    points -= [x0, y0]
    out = []
    for color in (None, 0.5, 1.0, 1.5):
        mag = load(O / "photT+0.json")[69]["psf"][-1]["mag"] + (color or 0)
        frames = []
        for j, (im, r) in enumerate(zip(obs, info)):
            ok = np.isfinite(im)
            q = np.nan_to_num(im - np.nanmedian(im))
            if color:
                for x, y in points + delta[j]:
                    u, v = np.rint([x, y]).astype(int)
                    sl = np.s_[v - 9 : v + 10, u - 9 : u + 10]
                    yy, xx = np.mgrid[-9:10, -9:10]
                    model = np.exp(
                        -((xx + u - x) ** 2 + (yy + v - y) ** 2)
                        / (2 * r["seeing"] ** 2)
                    )
                    q[sl] += model * ok[sl] * 10 ** (0.4 * (27 - mag)) / model.sum()
            z = gf(q, 2) - gf(q, 7)
            z[gf(ok.astype("f"), 2) < 0.92] = np.nan
            frames.append(z - np.nanmedian(z))
        a = np.array(frames)
        cal(a, info)
        hits = []
        for pt in points:
            v = sample(a, pt + delta)
            z = empirical(v, gr, norm)
            n = np.sum(gr & np.isfinite(v), axis=1)
            hits.append(
                dict(
                    n=n,
                    z=z,
                    original=bool(z[0] >= 5 and min(z[3:]) >= 3),
                    window=bool(
                        n[0] >= 5
                        and min(n[1:3]) >= 2
                        and z[0] >= 7
                        and min(z[1:]) >= 3
                        and (v > 0).sum() * 2 > n[0]
                    ),
                    four=bool(min(n[1:3]) >= 2 and z[0] >= 7 and min(z[1:3]) >= 3),
                )
            )
        print(
            color,
            [sum(q[k] for q in hits) for k in ["original", "window", "four"]],
            np.nanmedian([r["z"][0] for r in hits]),
            flush=True,
        )
        out.append(dict(color=color, hits=hits))
    dump(
        O / ("lineNOV.json" if line else "injectNOV.json"),
        clean(dict(offsets=xy, trials=out)),
    )


if __name__ == "__main__":
    test_injection("line" in cmd)
