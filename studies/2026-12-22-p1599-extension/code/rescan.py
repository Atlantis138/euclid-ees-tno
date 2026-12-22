"""Same detection and winner selection for the control, injected displacement and candidate."""

from plane import *
from forced import mad
from scipy.ndimage import maximum_filter


def filt(a, sig):
    valid = np.isfinite(a)
    a = np.where(valid, a - np.nanmedian(a), 0.0)
    m = gf(a, sig) - gf(a, 14)
    ok = gf(valid.astype("f"), sig) > 0.96
    ok[:16] = ok[-16:] = False
    ok[:, :16] = ok[:, -16:] = False
    m[~ok] = np.nan
    return (m - np.nanmedian(m)) / mad(m)


def rank(z, weights):
    return np.nansum(
        np.clip(z, -par["clip"], par["clip"]) * weights[:, None], 0
    ) / np.sqrt(np.sum(np.isfinite(z) * weights[:, None] ** 2, 0))


def control():
    grid = np.arange(-60, 61) * 0.1
    x, y = np.meshgrid(grid, grid)
    jobs = load(R / "inputs_ctrl.json")
    rng = np.random.default_rng(par["seed"])
    v = []
    wts = []
    fake = []
    for r in jobs:
        with fits.open(cache / r["f"]) as h:
            w = WCS(h[1].header).celestial
            c = np.array(r["pred"][0])
            xx, yy = w.all_world2pix(
                c
                + np.c_[x.ravel(), y.ravel()] / [3600 * np.cos(np.deg2rad(c[1])), 3600],
                0,
            ).T
            i = max(0, int(xx.mean()) - 200)
            j = max(0, int(yy.mean()) - 200)
            a = h[1].section[j : j + 400, i : i + 400].astype("f")
            sig = np.clip(h[1].header.get("FWHM", 4), 3, 9) / 2.355
            v.append(at(filt(a, sig), [yy - j, xx - i], order=1))
            wts.append(par["weights"][r["band"]])
            X, Y = np.meshgrid(np.arange(a.shape[1]), np.arange(a.shape[0]))
            cen = w.all_world2pix([c + np.array([1.3, -2.2]) / [3590, 3600]], 0)[0]
            g = np.exp(-0.5 * ((X - cen[0] + i) ** 2 + (Y - cen[1] + j) ** 2) / sig**2)
            u = rng.normal(size=a.shape) + 1.6 * g
            fake.append(at(filt(u, sig), [yy - j, xx - i], order=1))
    result = []
    for name, values, truth in [
        ("control", v, [0.0, 0.0]),
        ("injected", fake, [1.3, -2.2]),
    ]:
        z = rank(np.array(values), np.array(wts))
        tied = np.flatnonzero(z == np.nanmax(z))
        i = tied[
            np.nanargmax(
                np.nansum(np.array(values)[:, tied] * np.array(wts)[:, None], 0)
            )
        ]
        pos = np.array([x.flat[i], y.flat[i]])
        result.append(
            dict(
                name=name,
                offset=pos,
                truth=truth,
                miss=np.linalg.norm(pos - truth),
                score=z[i],
                ntied=(z == z[i]).sum(),
            )
        )
    save("plane_control", result)
    print(result, flush=True)
    assert max(r["miss"] for r in result) < 0.6


def science(row):
    pos = np.array(row["pos"])
    arr = np.full(ok.sum(), np.nan, "f")
    for path in row["files"]:
        with fits.open(cache / path) as h:
            head = h[1].header
            w = WCS(head).celestial
            xx, yy = w.all_world2pix(pos, 0, quiet=True).T
            i = max(0, int(np.min(xx)) - 115)
            j = max(0, int(np.min(yy)) - 115)
            i1 = min(head["NAXIS1"], int(np.max(xx)) + 115)
            j1 = min(head["NAXIS2"], int(np.max(yy)) + 115)
            if i1 - i < 60 or j1 - j < 60:
                continue
            sig = np.clip(head.get("FWHM", 4), 3, 9) / 2.355
            im = h[1].section[j:j1, i:i1].astype("f")
            z = filt(im, sig)
            a = interp(xx)(x, y)[ok] - i
            b = interp(yy)(x, y)[ok] - j
            vals = at(z, [b, a], order=1, cval=np.nan)
            np.copyto(arr, vals, where=np.isnan(arr))
    return arr


def scan():
    global ok, x, y
    d, x, y, ok = mesh()
    z = np.empty((len(d["imgs"]), ok.sum()), "f")
    with Pool(3) as pool:
        for i, v in enumerate(pool.map(science, d["imgs"])):
            z[i] = v
            if i % 20 == 0:
                print("frame", i, flush=True)
    np.save(Path(os.environ.get("TMPGRID", W)) / "full.npy", z)


def score():
    d, x, y, ok = mesh()
    z = np.load(Path(os.environ.get("TMPGRID", W)) / "full.npy", mmap_mode="r")
    weights = np.array([par["weights"][r["band"]] for r in d["imgs"]], dtype="f")
    group = np.array([r["group"] for r in d["imgs"]])
    days, idx = np.unique([int(r["mid"]) for r in d["imgs"]], return_inverse=True)
    rng = np.random.default_rng(par["seed"])
    signs = rng.choice([-1, 1], (par["random_date_signs"], len(days))).astype("f")
    peaks = np.full(len(signs), -np.inf)
    total = np.zeros(z.shape[1], "f")
    count = np.zeros((3, z.shape[1]), "i")
    parts = np.empty((3, z.shape[1]), "f")
    for j in range(0, len(total), 30000):
        s = slice(j, j + 30000)
        a = np.array(z[:, s])
        for g in range(3):
            count[g, s] = np.isfinite(a[group == g]).sum(0)
            parts[g, s] = rank(a[group == g], weights[group == g])
        use = count[:, s].min(0) >= par["min_per_group"]
        v = rank(a, weights)
        v[~use] = -np.inf
        total[s] = v
        if use.any():
            b = np.nan_to_num(np.clip(a, -par["clip"], par["clip"])) * weights[:, None]
            b /= np.sqrt(np.sum(np.isfinite(a) * weights[:, None] ** 2, 0))
            vals = signs[:, idx] @ b
            vals[:, ~use] = -np.inf
            peaks = np.maximum(peaks, np.max(vals, axis=1))
    X, Y = np.where(ok)
    loc = np.full(ok.shape, -np.inf)
    loc[ok] = total
    mx = (maximum_filter(loc, size=(31, 31)) == loc)[ok] & np.isfinite(total)
    winners = np.flatnonzero(mx)[np.argsort(-total[mx])[:16]]
    ties = np.flatnonzero(total == total.max())
    if len(ties) > 1:
        u = z[:, ties]
        raw = np.nansum(u * weights[:, None], 0) / np.sqrt(
            np.sum(np.isfinite(u) * weights[:, None] ** 2, 0)
        )
        winner = ties[np.nanargmax(raw)]
        winners = np.r_[winner, winners[winners != winner]][:16]
    results = []
    for idx0 in winners:
        xy = [x[X[idx0]], y[Y[idx0]]]
        q = profile_xy(xy)
        results.append(
            dict(
                q,
                score=total[idx0],
                parts=parts[:, idx0],
                coverage=count[:, idx0],
                id=idx0,
                exceed=(peaks >= total[idx0]).sum(),
                values=z[:, idx0],
            )
        )
    print(
        "range", np.percentile(peaks, [0, 50, 95, 100]), "groups", len(days), flush=True
    )
    print("top", [(q["z"], q["score"], q["parts"]) for q in results[:3]], flush=True)
    save(
        "plane_result",
        clean(
            dict(
                ntied=len(ties),
                trials=len(total),
                usable=np.isfinite(total).sum(),
                dates=days,
                controls=peaks,
                peaks=results,
            )
        ),
    )
    np.savez_compressed(W / "plane.npz", scores=total, parts=parts, coverage=count)


if __name__ == "__main__":
    control()
    if "target" in cmd:
        scan()
    if "score" in cmd:
        score()
