"""Local stellar position residuals in the actual DECam science pixels."""

from difference import *
from peak import peak


def run(item):
    r, stars, sky = item
    with fits.open(W / r["file"]) as hd:
        w = WCS(hd[1].header).celestial
        x0, y0 = w.all_world2pix([sky], 0)[0]
        X, Y = hd[1].header["NAXIS1"], hd[1].header["NAXIS2"]
        if min(x0, y0, X - x0, Y - y0) < 0:
            return None
        img = hd[1].data.astype("f")
    ra, de, e, n, g, b = stars.T
    t = Time(r["mjd"], format="mjd").jyear - 2016.0
    pos = np.c_[ra + t * e / 3.6e6 / np.cos(np.deg2rad(de)), de + t * n / 3.6e6]
    xx, yy = w.all_world2pix(pos, 0).T
    i = np.flatnonzero((xx > 20) & (yy > 20) & (xx < X - 20) & (yy < Y - 20))
    y, x = np.mgrid[-13:14, -13:14]
    radius = np.hypot(x, y)
    z = img[
        np.rint(yy[i]).astype(int)[:, None, None] + y,
        np.rint(xx[i]).astype(int)[:, None, None] + x,
    ]
    z -= np.nanmedian(z[:, radius > 10], axis=1)[:, None, None]
    ok = (np.max(z, (1, 2)) < 10000) & (np.max(z, (1, 2)) > 0)
    cx = xx[i] - np.rint(xx[i])
    cy = yy[i] - np.rint(yy[i])
    for _ in range(6):
        flux = z * np.exp(
            -0.5
            * ((x - cx[:, None, None]) ** 2 + (y - cy[:, None, None]) ** 2)
            / r["sig"] ** 2
        )
        total = flux.sum((1, 2))
        ok &= total > 0
        cx = (x * flux).sum((1, 2)) / total
        cy = (y * flux).sum((1, 2)) / total
    res = w.all_pix2world(np.c_[np.rint(xx[i]) + cx, np.rint(yy[i]) + cy], 0)
    offset = (res - pos[i]) * scale(sky)
    use = ok & (np.linalg.norm(offset, axis=1) < 0.8)
    out = dict(
        id=r["id"], file=r["file"], group=r["group"], n=int(use.sum()), w=r["response"]
    )
    if sum(use) >= 4:
        en = offset[use]
        med = np.median(en, 0)
        out.update(en=med, scatter=1.4826 * np.median(abs(en - med), 0))
    return out


def check(ctrl):
    tag = "control" if ctrl else "target"
    stars = catalogue(ctrl)
    target = load(R / ("stamps_" + tag + ".json"))["rows"]
    sky = {r["id"]: r["pos"] for r in target}
    cap = load(R / ("recover_" + tag + ".json"))["cap"]
    jobs = [
        (r, stars, sky[r["id"]])
        for r in load(R / ("maps_" + tag + ".json"))
        if r["id"] in sky and "response" in r
    ]
    rows = [j for j in Pool(3).map(run, jobs) if j]
    groups = []
    for i in [-1, 0, 1] + ([] if ctrl else [2]):
        sel = [r for r in rows if "en" in r and (r["group"] == i or i == -1)]
        en = np.array([r["en"] for r in sel])
        wt = np.minimum(cap, [r["w"] for r in sel]) ** 2
        groups.append(
            dict(
                group=i,
                n=len(sel),
                weighted=np.average(en, axis=0, weights=wt),
                median=np.median(en, 0),
                p95=np.percentile(np.linalg.norm(en, axis=1), 95),
            )
        )
    print(tag, len(rows), groups[0], flush=True)
    save("registration_" + tag, dict(rows=rows, groups=groups))
    if ctrl:
        assert np.linalg.norm(groups[0]["weighted"]) < 0.3


if __name__ == "__main__":
    check(True)
    check(False)
