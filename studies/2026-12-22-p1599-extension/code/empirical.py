"""Empirical stellar responses in HSC, paired with fixed-weight translated blank photometry."""

from subaru import *
import sep
from gaia_check import catalog

starlist = catalog("hsc")
from scipy.spatial import cKDTree

U, V = np.meshgrid(np.arange(-19, 20), np.arange(-19, 20))
rr = np.hypot(U, V)


def stars(a, good, w, c, t):
    a = np.ascontiguousarray(np.where(good, a - np.median(a[good]), 0), dtype="f")
    sig = mad(a[good])
    stars = sep.extract(a, 5.0, err=sig, mask=~good, minarea=6)
    if not len(stars):
        return [], []
    loc = np.column_stack([stars["x"], stars["y"]])
    sep2 = cKDTree(loc).query(loc, k=2)[0][:, 1]
    xy0 = w.all_world2pix([c], 0)[0]
    dt = Time(t, format="mjd").jyear - 2016
    cat = starlist[:, :2] + starlist[:, 2:4] * dt / 3.6e6 / [
        np.cos(np.deg2rad(c[1])),
        1.0,
    ]
    tree = cKDTree(cat * [3600 * np.cos(np.deg2rad(c[1])), 3600])
    d, _ = tree.query(w.all_pix2world(loc, 0) * [3600 * np.cos(np.deg2rad(c[1])), 3600])
    info = []
    ps = []
    for k in np.argsort(stars["a"]):
        if d[k] > 0.7:
            continue
        z = stars[k]
        x, y = loc[k]
        edge = min(x, y, a.shape[1] - 1 - x, a.shape[0] - 1 - y)
        if edge <= 20 or np.linalg.norm(loc[k] - xy0) <= 25 or sep2[k] <= 16:
            continue
        if not (1 <= np.sqrt(z["a"] * z["b"]) <= 4 and z["b"] >= 0.75 * z["a"]):
            continue
        i, j = int(round(x)), int(round(y))
        sl = np.s_[j - 19 : j + 20, i - 19 : i + 20]
        if not good[sl][rr <= 11].all():
            continue
        p = at(a[sl], [V + 19 + y - j, U + 19 + x - i], order=3, mode="nearest")
        p -= np.median(p[(rr >= 13) & (rr < 17)])
        p[rr > 12] = 0
        f = p[rr <= 10].sum()
        if f < 25 * sig * np.sqrt((rr <= 10).sum()):
            continue
        info.append([x, y, z["a"], z["b"], f, d[k]])
        ps.append(p / f)
        if len(ps) == 20:
            break
    return info, ps


def shapes(tag, rows):
    key, day = samples[tag]
    out = {}
    with tarfile.open(cache / "warp" / (key + ".tar")) as tar:
        for m in tar:
            if not m.name.endswith(".fits"):
                continue
            vid = m.name.split("-")[-1].split(".")[0]
            if vid not in rows:
                continue
            c = rows[vid]["c"]
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                w = WCS(h[1].header)
                x, y = w.all_world2pix(*c, 0)
                sl = np.s_[
                    max(0, int(y) - 550) : int(y) + 551,
                    max(0, int(x) - 550) : int(x) + 551,
                ]
                a = h[1].data[sl].astype("f")
                var = h[3].data[sl]
                good = (
                    np.isfinite(a)
                    & (h[2].data[sl] & 6047 == 0)
                    & np.isfinite(var)
                    & (var > 0)
                )
                ww = w.slice(sl)
                u0, v0 = ww.all_world2pix([c], 0)[0]
                yy, xx = np.ogrid[: a.shape[0], : a.shape[1]]
                good &= (xx - u0) ** 2 + (yy - v0) ** 2 > 100**2
                out[vid] = stars(a, good, ww, c, rows[vid]["tm"])
    return [out[k] for k in rows]


def normalize(ps):
    a = np.median(ps, axis=0)
    return a / a[rr <= 10].sum()


def response(p, src, b):
    # Convolve on an extended array. Evaluate at surrounding pixel centers with the actual phase.
    im = np.pad(p, 46)
    ker = gf(im, 2.0) - gf(im, 10.0)
    val = np.zeros(len(src))
    for j in (0, 1):
        for i in (0, 1):
            x, y = (np.floor(b) + [i, j]).T
            r = (1 - abs(x - b[:, 0])) * (1 - abs(y - b[:, 1]))
            val += r * at(ker, [y - src[:, 1] + 65, x - src[:, 0] + 65], order=3)
    return val


def check(p, src):
    # Independent direct rendering, two-dimensional filtering and bilinear readout.
    a = np.zeros((151, 151))
    x, y = src - np.floor(src)
    a[56:95, 56:95] = at(p, [V + 19 - y, U + 19 - x], order=3)
    expected = response(p, src[None], src[None])[0]
    measured = at(gf(a, 2.0) - gf(a, 10.0), [[75 + y], [75 + x]], order=1)[0]
    assert abs(expected - measured) < 1.0e-5
    return [expected, measured]


def library(tag):
    rows = {r["visit"]: r for r in load(R / ("sub_" + tag + ".json"))["rows"]}
    lib = dict(zip(rows, shapes(tag, rows)))
    print(tag, "calibrators", [(v, len(q[1])) for v, q in lib.items()], flush=True)
    return lib


def run(tag, lib):
    ref = load(R / ("sub_" + tag + ".json"))
    rows = {r["visit"]: r for r in ref["rows"]}
    fs = {r["visit"]: (a, w) for r, a, w in frames(tag) if r["visit"] in rows}
    shapes0 = [lib.get(k, ([], [])) for k in rows]
    pool = [p for info, ps in lib.values() for p in ps]
    fallback = normalize(pool)
    ps = [normalize(arr) if len(arr) >= 3 else fallback for _, arr in shapes0]
    n = len(rows)
    cc = np.array([r["c"] for r in rows.values()])
    tm = np.array([r["tm"] for r in rows.values()])
    wt = np.array([r["noise"] ** -2 for r in rows.values()])
    zp = np.array([r["zp"] for r in rows.values()])
    assert np.allclose(zp, 27.0)
    valid = (
        np.linalg.norm((cc[:, None, :] - cc[None, :, :]) * [3590, 3600], axis=-1) > 2.5
    )
    a = []
    response_rows = []
    checks = []
    for i, c in enumerate(cc):
        sky = []
        resp = []
        for j, k in enumerate(rows):
            if i != j and not valid[i, j]:
                continue
            im, w = fs[k]
            b = xy(w, c, sh * 0.67)
            src = xy(w, cc[j], sh * 0.67)
            m = at(im, b.T[::-1], order=1, cval=np.nan)
            f = response(ps[j], src, b)
            if i == j:
                own = m
                source = f
                checks.append(check(ps[j], src[0]))
            else:
                sky.append(m)
                resp.append(f)
        sky = np.array(sky)
        w = np.isfinite(sky) * wt[valid[i], None]
        w = w / w.sum(0)
        a.append(own - np.sum(w * np.nan_to_num(sky), 0))
        response_rows.append(source - np.sum(w * np.array(resp), 0))
    a = np.array(a)
    resp = np.array(response_rows)
    ids = np.flatnonzero(np.isfinite(a).all(0) & (np.arange(a.shape[1]) > 0))[:500]
    early = tm < 0.5 * (tm.min() + tm.max())
    diag = {}
    pre = []
    for key, use in [("all", np.ones(n, bool)), ("early", early), ("late", ~early)]:
        w = np.isfinite(a[use]) * wt[use, None]
        w = w / w.sum(0)
        b = np.sum(w * np.nan_to_num(a[use]), 0)
        scale = np.sum(w * np.nan_to_num(resp[use]), 0)
        good = np.isfinite(b) & (np.isfinite(a[use]).sum(0) >= 0.75 * use.sum())
        good[0] = False
        z = (b - np.median(b[good])) / mad(b[good])
        assert abs(z[0] - ref["difference"][key]["score"]) < 0.001
        f = (b - np.median(b[good])) / scale
        diag[key] = dict(
            score=z[0],
            flux=f[0],
            flux_mad=mad(f[good]),
            mag_proxy=27 - 2.5 * np.log10(f[0]) if f[0] > 0 else None,
            unit=scale[0],
            nblank=good.sum(),
        )
        pre.append((z[ids], scale[ids] / mad(b[good])))
    out = dict(
        visit=list(rows),
        stars=[r[0] for r in shapes0],
        fallback=[k for k, (_, p) in zip(rows, shapes0) if len(p) < 3],
        checks=checks,
        diagnostics=diag,
        translations=ids,
        injections=[],
    )
    base = 24.655 + (0.8 if tag in ["Nov", "SEG"] else 0.0)
    for m in base + np.array([-0.5, 0, 0.5, 1.0]):
        y = np.array([z + scale * 10 ** (0.4 * (27 - m)) for z, scale in pre])
        lose = np.argmax(
            np.vstack((y < np.array([[7], [3], [3]]), np.ones(len(ids)))), 0
        )
        out["injections"].append(
            dict(
                mag=m,
                median=np.median(y, axis=1),
                pass_joint=np.sum(y[0] >= 7),
                pass_all=np.sum(lose == 3),
                first_loss_or_pass=lose,
                below_observed=np.sum(y[0] <= diag["all"]["score"]),
            )
        )
    print(
        tag,
        [len(q[0]) for q in shapes0],
        len(ids),
        diag,
        [
            (v["mag"], v["pass_joint"], v["pass_all"], v["below_observed"])
            for v in out["injections"]
        ],
        flush=True,
    )
    save("emp_" + tag, clean(out))
    if tag.startswith("SE"):
        assert (
            diag["all"]["score"] >= 7
            and abs(diag["all"]["mag_proxy"] - ref["difference"]["all"]["mag"]) < 0.6
        )
    return fallback


if __name__ == "__main__":
    for s, k in [("SER", "Oct"), ("SEG", "Nov")]:
        lib = library(k)
        if not any(len(p) for _, p in lib.values()):
            print("empty", k)
            continue
        try:
            run(s, lib)
        except AssertionError:
            print("failed calibration", s)
            continue
        if "target" in cmd:
            run(k, lib)
