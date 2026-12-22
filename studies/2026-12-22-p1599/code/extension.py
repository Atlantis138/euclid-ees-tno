"""DECam principal-profile tests. Store only scan summaries and the per-visit consensus."""

from noir import *
from fit import track
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.ndimage import gaussian_filter as gf, map_coordinates as at
from scan import mad


def scale(q):
    return np.array([3600 * np.cos(np.radians(q[1])), 3600])


from collections import Counter

profile = load(O / "profile.json")
s = np.array([r["s"] for r in profile])
params = np.array([r["p"] for r in profile])
grid = np.linspace(-3.44, 3.44, 1721)
rng = np.random.default_rng(settings["seed"])
shifts = np.r_[0.0, rng.uniform(5, 100, 500) * rng.choice([-1.0, 1.0], 500)]


def frame(r, folder="sample"):
    fns = r.get("files", [])
    path = W / (folder + "/" + r["md5sum"] + ".npz")
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        return
    out = np.full((len(shifts), len(grid)), np.nan, "f")
    info = []
    for f in fns:
        with fits.open(W / f) as hd:
            h = hd[1].header
            w = WCS(h).celestial
            jd = (
                Time(hd[0].header["DATE-OBS"]).jd
                + float(hd[0].header["EXPTIME"]) / 172800
            )
            fn = track(Time([jd], format="jd"), W84)
            coords = np.array([fn(p)[0] for p in params])
            co = scale(coords[43])
            tangent = (coords[44] - coords[42]) * co
            normal = np.array([-tangent[1], tangent[0]]) / np.linalg.norm(tangent)
            dx = np.linspace(-101, 101, 9)
            a, b = w.all_world2pix(
                *(coords[None, :, :] + dx[:, None, None] * normal / co).transpose(
                    2, 0, 1
                ),
                0,
                quiet=True
            )
            x0 = max(0, int(a.min()) - 100)
            y0 = max(0, int(b.min()) - 100)
            x1 = min(h["NAXIS1"], int(a.max()) + 100)
            y1 = min(h["NAXIS2"], int(b.max()) + 100)
            if x1 <= x0 or y1 <= y0:
                continue
            img = hd[1].section[y0:y1, x0:x1].astype("f")
            sig = np.clip(h.get("FWHM", 4), 3, 9) / 2.355
            v = img - np.nanmedian(img)
            ok = np.isfinite(v)
            v = np.nan_to_num(v)
            a1 = gf(v, sig) - gf(v, 14)
            noise = mad(a1[ok])
            if noise <= 0 or not np.isfinite(noise):
                continue
            z = (a1 - np.nanmedian(a1)) / noise
            z[~ok] = np.nan
            z[:16] = z[-16:] = np.nan
            z[:, :16] = z[:, -16:] = np.nan
            X, Y = [
                RectBivariateSpline(dx, s, q)(
                    shifts[:, None], grid[None, :], grid=False
                ).astype("f")
                for q in [a - x0, b - y0]
            ]
            vals = at(z, [Y, X], order=1, cval=np.nan)
            np.copyto(out, vals, where=np.isnan(out))
            info.append([jd, sig, noise])
    np.savez(path, scores=out, info=np.array(info))


def score(R, Z):
    if len(R) == 0:
        return np.full(Z.shape[1:], np.nan)
    w = np.array([settings["weights"][r["ifilter"][0]] for r in R], dtype="f")[
        :, None, None
    ]
    good = np.isfinite(Z)
    score = np.nansum(np.clip(Z, -4, 4) * w, axis=0) / np.sqrt(
        np.sum(w**2 * good, axis=0)
    )
    n = good.sum(0)
    score[(n < 5) | (n < 0.5 * np.median(n, axis=0))] = np.nan
    sky = score[1:]
    return (score - np.nanmedian(sky)) / mad(sky)


def scan(tag):
    rows = load(O / ("jobs_" + tag + ".json"))
    R = []
    data = []
    for r in rows:
        if not r.get("files"):
            continue
        frame(r)
        d = np.load(W / ("sample/" + r["md5sum"] + ".npz"))
        Z = d["scores"]
        if np.isfinite(Z).any():
            R.append(r)
            data.append(Z)
    print("usable", len(R), Counter(r["caldat"][:4] for r in R), flush=True)
    if not R:
        return
    Z = np.array(data)

    def group(sel):
        ii = np.flatnonzero(sel)
        return score([R[i] for i in ii], Z[ii])

    cuts = {"recent": "2023", "old": "2017"}
    select = (
        np.arange(len(R)) < len(R) // 2
        if tag == "validation"
        else np.array([r["caldat"] < cuts[tag] for r in R])
    )
    z = score(R, Z)
    a = group(select)
    b = group(~select)
    eligible = (z >= 7) & (a >= 3) & (b >= 3)
    eligible &= (
        (np.isfinite(Z[select]).sum(0) >= 10)
        & (np.isfinite(Z[~select]).sum(0) >= 10)
        & ((Z > 0).sum(0) * 2 > np.isfinite(Z).sum(0))
    )
    stat = np.where(eligible, np.minimum(a, b), -100)
    imax = stat.argmax(1)

    def safe(x):
        return np.where(np.isfinite(x), x, -999)

    result = dict(
        tag=tag,
        shifts=shifts,
        dates=[r["dateobs_center"] for r in R],
        grid=grid,
        all=safe(z[0]),
        A=safe(a[0]),
        B=safe(b[0]),
        maxima=safe(np.nanmax(z, axis=1)),
        paired_max=stat.max(1),
        nA=int(select.sum()),
        nB=int((~select).sum()),
    )
    if tag == "validation":
        train = load(O / "extension_recent.json")
        index = train["best_index"] if train["passed"] else 860
    else:
        index = int(imax[0]) if np.any(eligible[0]) else int(np.nanargmax(z[0]))

    def diag(i):
        vals = Z[:, 0, i]
        return dict(
            s=grid[i],
            score=safe([z[0, i], a[0, i], b[0, i]]),
            n=[int(np.isfinite(vals[q]).sum()) for q in [select, ~select]],
            per_frame=safe(vals),
            positive_dates=[
                len(set(r["caldat"] for r, m, v in zip(R, q, vals) if m and v > 0))
                for q in [select, ~select]
            ],
        )

    p = (1 + np.sum(stat[1:].max(1) >= stat[0].max())) / 501
    covered = np.isfinite(z[1:, index])
    pv = (1 + np.sum(z[1:, index] >= z[0, index])) / (1 + covered.sum())
    passed = bool(
        (p < 0.01 and min(diag(index)["positive_dates"]) >= 2 and eligible[0, index])
        if tag != "validation"
        else (pv < 0.01 and z[0, index] >= 4 and min(a[0, index], b[0, index]) >= 2)
    )
    result.update(
        p=float(p),
        fixed_tail=float(pv),
        n_fixed=covered.sum(),
        passed=passed,
        best_index=index,
        best=diag(index),
        nominal=diag(860),
        trial_counts=eligible.sum(1),
    )
    dump(O / ("extension_" + tag + ".json"), result)
    print(
        tag,
        passed,
        p,
        pv,
        diag(index)["s"],
        diag(index)["score"],
        diag(860)["score"],
        flush=True,
    )


if __name__ == "__main__":
    scan(cmd[0])
