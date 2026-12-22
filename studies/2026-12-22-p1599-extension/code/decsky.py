"""Native InstCal forced data, calibration on Gaia stars and robust static subtraction."""

from forced import *
from scipy.ndimage import binary_erosion
from scipy.interpolate import RectBivariateSpline
import sep


@lru_cache(None)
def stars(k):
    return np.loadtxt(W / "gaia" / (k + ".csv"), skiprows=1, delimiter=",")


def fieldcal(img, w, c, sig, mid):
    k = (
        "june"
        if 16.5 < c[0] < 25
        else (
            "control"
            if abs(c[0] - 12.71) < 0.01 and abs(c[1] - 5.509) < 0.01
            else ("old" if mid < 59000 else "recent")
        )
    )
    cat = stars(k)
    cat = cat[
        (np.abs((cat[:, 0] - c[0] + 180) % 360 - 180) < 0.55)
        & (np.abs(cat[:, 1] - c[1]) < 0.55)
    ]
    t = Time(mid, format="mjd").jyear - 2016
    pred = cat[:, :2] + cat[:, 2:4] * t / 3.6e6 / [np.cos(np.deg2rad(c[1])), 1]
    x, y = w.all_world2pix(pred, 0, quiet=True).T
    ids = np.flatnonzero(
        (x > 28) & (x < img.shape[1] - 29) & (y > 28) & (y < img.shape[0] - 29)
    )
    if not len(ids):
        return dict(n=0)
    i = np.rint(x[ids]).astype(int)
    j = np.rint(y[ids]).astype(int)
    a = img[j[:, None, None] + Y, i[:, None, None] + X].astype(float)
    a -= np.nanmedian(a[:, X**2 + Y**2 > 13**2], axis=1)[:, None, None]
    a[:, X**2 + Y**2 > 11**2] = 0
    flux = a.sum((1, 2))
    dx = (a * X).sum((1, 2)) / flux + i - x[ids]
    dy = (a * Y).sum((1, 2)) / flux + j - y[ids]
    ok = (flux > 0) & (np.hypot(dx, dy) < 1.8) & (a.max((1, 2)) < 12000)
    if not np.any(ok):
        return dict(n=0)
    zp = cat[ids[ok], 4] + 2.5 * np.log10(flux[ok])
    return dict(
        n=int(ok.sum()),
        zp_proxy=np.median(zp),
        scatter=mad(zp),
        dx=np.median(dx[ok]),
        dy=np.median(dy[ok]),
    )


def project(sc, w, im, wr):
    yy, xx = [np.linspace(0, n - 1, 15) for n in sc.shape]
    a, b = np.meshgrid(xx, yy)
    pix = wr.all_world2pix(
        w.all_pix2world(np.c_[a.ravel(), b.ravel()], 0), 0, quiet=True
    )
    u, v = [
        RectBivariateSpline(yy, xx, r.reshape(a.shape))(
            np.arange(sc.shape[0]), np.arange(sc.shape[1])
        )
        for r in pix.T
    ]
    return at(im, [v, u], order=1, cval=np.nan)


def diff(sc, ref, sig, center):
    valid = np.isfinite(sc) & np.isfinite(ref)
    a = np.where(valid, sc - np.nanmedian(sc[valid]), 0.0)
    b = np.where(valid, ref - np.nanmedian(ref[valid]), 0.0)
    ok = gf(valid.astype("f"), max(2, sig)) > 0.995
    sky = gf(b, 13)
    ref0 = gf(b, sig)
    basis = [
        ref0 - sky,
        gf(b, sig * 1.43) - sky,
        gf(b, 2 * sig) - sky,
        *np.gradient(ref0),
    ]
    orig = gf(a, sig) - gf(a, 13)
    yy, xx = np.indices(sc.shape)
    use = (
        ok
        & (np.hypot(xx - center[0], yy - center[1]) > 15)
        & (np.abs(orig) < 80 * mad(orig[ok]))
    )
    if use.sum() < 2400:
        return None
    m = np.array([r[use] for r in basis], float).T
    v = orig[use].astype(float)
    if not np.linalg.norm(m) > 0:
        return None
    wt = np.ones(len(v))
    for _ in range(4):
        M = m.T @ (m * wt[:, None])
        beta = np.linalg.solve(
            M + np.eye(len(M)) * 1.0e-6 * np.trace(M), m.T @ (v * wt)
        )
        res = v - m @ beta
        wt = np.minimum(1.0, 3 * mad(res) / np.maximum(np.abs(res), 1.0e-10))
    pred = sum(q * r for q, r in zip(beta, basis))
    z = orig - pred
    for im in [z, pred]:
        im[~ok] = np.nan
    return z, pred, beta


def measure(r):
    key = r["expnum"]
    c = np.array(r["pred"][0])
    path = (W if r["source"] == "new" else cache) / r["f"]
    with fits.open(path) as hd:
        assert key == hd[0].header["EXPNUM"]
        h = hd[1].header
        sig = float(np.clip(h.get("FWHM", 4), 3, 9) / 2.355)
        w = WCS(h).celestial
        raw = hd[1].data.astype("f")
    cal = fieldcal(raw, w, c, sig, r["mid"])
    x, y = w.all_world2pix(*c, 0)
    sl = np.s_[max(0, int(y) - 155) : int(y) + 156, max(0, int(x) - 155) : int(x) + 156]
    sc = raw[sl]
    ws = w.slice(sl)
    del raw
    band = r["band"]
    expected = (
        10 ** (0.4 * (cal["zp_proxy"] - config["r"] - config["color"][band]))
        if cal["n"] >= 4
        else np.nan
    )
    base = dict(
        id=r["id"],
        mid=r["mid"],
        expnum=key,
        source=r["source"],
        pred=r["pred"],
        sig=sig,
        band=band,
        cal=cal,
    )
    if r["source"] == "new" and (cal["n"] < 4 or cal.get("scatter", 1) > 0.55):
        return dict(base, error="inadequate Gaia field registration")
    out = eval_one(sc, ws, c, r["pred"][1:], sig, expected)
    if isinstance(out, str):
        return dict(base, error=out)
    a, vals, stamp = out
    base.update(a)
    dat = dict(raw=vals, raw_stamp=stamp)
    if "ref" in r:
        im, hr = fits.getdata(W / r["ref"], header=True)
        ref = project(sc, ws, im.squeeze().astype("f"), WCS(hr).celestial)
        center = ws.all_world2pix(c[None], 0)[0]
        z = diff(sc, ref, sig, center)
        if z is not None:
            im, static, beta = z
            b = xy(ws, c, sh)
            v = at(im, b.T[::-1], order=1, cval=np.nan)
            sd = mad(v[1:])
            if np.isfinite(v[0]) and np.isfinite(v[1:]).sum() >= 1000 and sd > 0:
                med = np.nanmedian(v[1:])

                def score(pts):
                    return (at(im, pts.T[::-1], order=1, cval=np.nan) - med) / sd

                loc = xy(ws, c, grid)
                src = (
                    at(static, loc.T[::-1], order=1, cval=np.nan).reshape(X.shape) / sd
                )
                base.update(
                    diff=v[0] / sd - med / sd,
                    dnoise=sd,
                    model=beta,
                    static=src[18, 18],
                    dresponse=base["response"] * base["noise"] / sd,
                )
                if len(r["pred"]) > 1:
                    base["dalt"] = score(ws.all_world2pix(np.array(r["pred"][1:]), 0))
                dat.update(
                    diff=(v - med) / sd,
                    diff_stamp=score(loc).reshape(X.shape),
                    static=src,
                )
    np.savez_compressed(W / "meas" / f"{key}.npz", **dat)
    return base


def process(k):
    (W / "meas").mkdir(exist_ok=True)
    if k != "ctrl":
        a = load(R / "ctrl_direct.json")["groups"]["red"]
        assert a["score"] >= 7 and a["peak_distance"] <= 0.60
        assert load(R / "ctrl_difference.json")["groups"]["red"]["score"] >= 7
    jobs = load(R / ("refs_" + k + ".json"))
    out = []
    for q in Pool(3).map(measure, jobs):
        out.append(q)
        print(k, len(out), q["expnum"], q.get("error", q["cal"]["n"]), flush=True)
    save("dec_" + k, clean(out))


def report(k, diff=False):
    data = load(R / ("dec_" + k + ".json"))
    rows = []
    ims = []
    vals = []
    bad = []
    for r in data:
        if "error" in r or (diff and "diff" not in r):
            bad.append([r["expnum"], r.get("error", "no template")])
            continue
        if k == "new" and r["mid"] >= Time("2014-02-01").mjd:
            continue
        d = np.load(W / "meas" / f"{r['expnum']}.npz")
        key = "diff" if diff else "raw"
        if diff:
            r = dict(r, response=r["dresponse"], score=r["diff"], alt=r.get("dalt", []))
        rows.append(r)
        vals.append(d[key])
        ims.append(d[key + "_stamp"])
    split = (
        np.arange(len(rows)) < len(rows) // 2
        if k == "ctrl"
        else np.array([r["mid"] < Time("2013-11-01").mjd for r in rows])
    )
    run_test(
        k + ("_difference" if diff else "_direct"),
        rows,
        vals,
        ims,
        bad,
        split,
        k == "ctrl",
    )


if __name__ == "__main__":
    tag = cmd[0]
    if "view" in cmd:
        for suffix in ["direct", "difference"]:
            plot(
                tag + "_" + suffix,
                "DECam   /   "
                + ("2013 SE106" if tag == "ctrl" else "P1-599")
                + "   /   "
                + suffix,
            )
    else:
        if "report" not in cmd:
            process(tag)
        if tag != "prior":
            report(tag)
            report(tag, True)
