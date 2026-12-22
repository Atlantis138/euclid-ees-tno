"""Subpixel image transfer, date signs and PSF diagnostics. Retrospective only."""

from recover import *
from stamps import measure, X, Y, combine
from peak import peak
from collections import defaultdict
from scipy.ndimage import gaussian_filter1d


def render(xy, sig, hp, rad):
    # Exact separable filtering of a unit-flux Gaussian at each subpixel location.
    # Use linearity to superpose on real filtered images without relearning any coefficients.
    f = np.vstack([xy, [0.0, 0.0]]) % 1
    pixels = np.arange(-85, 87)
    psf = np.exp(-0.5 * ((pixels - f[:, :, None]) / sig) ** 2)
    psf /= psf.sum(-1, keepdims=True)

    def blur(s):
        a = gaussian_filter1d(psf, s, axis=2)
        i = np.arange(-rad, rad + 1) + 85
        p = a[:, :, i] * (1 - f[:, :, None]) + a[:, :, i + 1] * f[:, :, None]
        return p[:, 1, :, None] * p[:, 0, None, :]

    m = blur(sig) - blur(hp)
    return m[:-1], m[-1, rad, rad]


def grades(z, g, eligible):
    keep = np.isfinite(z) & np.all(np.isfinite(g), axis=0) & eligible
    ok = z >= 7
    paired = (g >= 3).sum(0) >= 2
    return dict(
        median=np.nanmedian(z),
        season=np.nanmedian(g, axis=1),
        invalid=sum(~keep),
        below7=sum(keep & ~ok),
        split_loss=sum(keep & ok & ~paired),
        passed=sum(keep & ok & paired),
        z=safe(z),
        groups=safe(g),
    )


def decam(ctrl):
    tag = "control" if ctrl else "target"
    rows = load(R / ("maps_" + tag + ".json"))
    jobs = {r["md5sum"]: r for r in sample_rows(ctrl)}
    src = load(R / ("recover_" + tag + ".json"))
    shifts = np.array(src["shifts"][1:101])
    grid = np.linspace(-2, 2, 41 if ctrl else 1001)
    t = np.linspace(-2, 2, 21)
    savepoint = load(R / "transport.json")
    model = (
        None
        if ctrl
        else tuple(np.array([j[k] for j in savepoint]) for k in ["s", "p", "axis"])
    )
    ix = (10, len(grid) // 2)
    iy = ix if ctrl else (14, 486)
    ps = np.zeros((100, 47, 47))
    vs = ps.copy()
    total = []
    samp = []
    base = []
    occ = []
    stamps = []
    ss = []
    for key, sub in groupby(rows, key=lambda r: r["id"]):
        avail = [r for r in sub if "response" in r]
        if not avail:
            continue
        job = jobs[key]
        g = job["group"]
        xy, unit, err = curve(avail[0], job, grid, t, model, ctrl)
        center = xy[ix] + unit * shifts[:, None]
        a = np.zeros(xy.shape[:2], "f")
        w = np.zeros_like(a)
        weight = np.zeros(100)
        real = np.zeros(100)
        inc = np.zeros(100)
        cut = None
        for r in avail:
            im = np.load(D / "maps" / r["path"])["z"]
            val = at(im, [xy[:, :, 1], xy[:, :, 0]], order=1, cval=np.nan)
            ok = np.isfinite(val) & (w == 0)
            wt = min(src["cap"], r["response"])
            a[ok] = np.clip(val[ok], -4, 4) * wt
            w[ok] = wt
            if ok[iy]:
                x, y = xy[iy]
                cut = at(im, [y + Y, x + X], order=1, cval=np.nan)
            x, y = center.T
            patches = at(
                im, [y[:, None, None] + Y, x[:, None, None] + X], order=1, cval=np.nan
            )
            good = np.isfinite(patches[:, 23, 23]) & (weight == 0)
            if not good.any():
                continue
            p, norm = render(center, r["sig"], 14, 23)
            inject = p * r["response"] / norm
            weight[good] = wt
            real[good] = patches[good, 23, 23]
            inc[good] = inject[good, 23, 23]
            z = patches[good] + inject[good]
            ps[good] += np.nan_to_num(np.clip(z, -4, 4)) * wt
            vs[good] += np.isfinite(z) * wt**2
        day = int(avail[0]["mjd"])
        total.append((day, g, a, w**2))
        samp.append((g, weight, real, inc))
        if cut is not None:
            stamps.append(cut)
            ss.append((day, g, w[iy]))

    def calibrate(x, q):
        return (x - q[0]) / q[1]

    def norm(p):
        return calibrate(p, src["normalization"])

    # Reuse the exact target validity surface. No sign is changed within a date.
    valid = np.ones(a.shape, bool) if ctrl else np.load(R / "surface.npz")["valid"]
    days = sorted({r[0] for r in total})
    matrix = np.zeros((len(days), valid.sum()), "f")
    denom = np.zeros(valid.sum(), "f")
    for day, g, a, w2 in total:
        matrix[days.index(day)] += a[valid]
        denom += w2[valid]
    matrix /= np.sqrt(denom)
    z = norm(matrix.sum(0))
    assert abs(z.max() - src["best"]["z"]) < 2e-4
    rng = np.random.default_rng(par["seed"])
    sg = rng.choice([-1, 1], (2000, len(days))).astype("f")
    m = np.concatenate([norm(u @ matrix).max(1) for u in np.array_split(sg, 20)])
    out = dict(days=days, maximum=z.max(), higher=sum(m >= z.max() - 1e-5), trials=m)
    print(tag, "signs", z.max(), out["higher"], flush=True)
    group = np.array([q[0] for q in samp])
    wi, bg, inject = np.stack([q[1:] for q in samp], axis=1)

    def get(sel, delta, cal):
        v = np.sum(wi[sel] * np.clip(bg[sel] + delta * inject[sel], -4, 4), axis=0)
        return calibrate(v / np.linalg.norm(wi[sel], axis=0), cal)

    out["injections"] = {}
    for mag in [23.0, 24.0, 24.6]:
        delta = 10 ** (0.4 * (24.6 - mag))
        z = get(group >= 0, delta, src["normalization"])
        gs = np.array([get(group == j, delta, c) for j, c in enumerate(src["cal"])])
        ok = np.logical_and.reduce(
            [
                (
                    (wi[group == j] > 0).sum(0)
                    >= max(5, 0.5 * np.median((wi[group == j] > 0).sum(0)))
                )
                for j in range(len(gs))
            ]
        )
        out["injections"][str(mag)] = grades(z, gs, ok)
    stamps = np.array(stamps)
    day, group, w = np.array(ss).T

    def assess(sel):
        cut = combine(stamps[sel], w[sel])
        z = norm(cut[23, 23])
        g = [
            calibrate(
                combine(stamps[sel & (group == i)], w[sel & (group == i)])[23, 23], c
            )
            for i, c in enumerate(src["cal"])
        ]
        return dict(
            n=sum(sel), joint=z, groups=g, core=measure(cut), wide=measure(cut, 11.45)
        )

    out["all"] = assess(w > 0)
    out["no_59827"] = assess(day != 59827)
    for label, rad in [("core", 6), ("wide", 11.45)]:
        tests = [measure(a, rad) for a in ps / np.sqrt(vs)]
        out[label] = tests
        vals = np.array([[r["offset"], r["fwhm"]] for r in tests])
        print(label, np.percentile(vals, [5, 50, 95], 0), out["all"][label], flush=True)
    save("conditional_" + tag, out)
    if ctrl:
        assert out["all"]["core"]["offset"] < 0.5


if __name__ == "__main__":
    decam(True)
    decam(False)
