from stamps import *
from inject import mags

mm = np.median(mags())


def context(k, psf):
    dates = Time([q["mjd"] for q in psf[:2]], format="mjd")
    pos = np.array([q["pos"] for q in psf[:2]])
    v = residual(pos[1:], pos[:1])[0] / (np.ptp(dates.mjd) * 24)
    fn = track(dates)
    return dates, fn, pos, v


def fitsky(k, psf, sd=None, init=None, sigma=0.08):
    dates, fn, pos, v = context(k, psf)
    if init is None:
        init = load(O / (k + ".json"))["state"]
    f = solve(init, [(fn, pos, sigma)], sd=sd)
    f["r"] = residual(fn(f["p"]), pos)
    f["v"] = v
    f["pass"] = bool(
        f["converged"]
        and f["el"][0] > 0
        and f["chi2"] < 3 * f["dof"]
        and f["maxz"] < 4
        and np.max(np.linalg.norm(f["r"], axis=1)) < 0.5
    )
    return f


def qualify(k):
    out = []
    for a in load(O / ("phot" + k + ".json")):
        ps = a["psf"]
        if (
            not all(ps)
            or min(q["n"] for q in ps) < 2
            or not mm - 1 <= ps[-1]["mag"] <= mm + 1.5
            or not all(0.6 <= q["ratio"] <= 1.6 for q in ps)
        ):
            continue
        f = fitsky(k, ps)
        g = fitsky(k, ps, 0.2)
        out.append(dict(id=a["id"], rank=a["rank"], noP5=f, withP5=g))
        print(
            a["id"],
            np.round(f["v"], 4),
            f["pass"],
            np.round([f["chi2"], f["maxz"], *f["p"][4:], *f["p5_res"], g["chi2"]], 4),
            flush=True,
        )
    dump(O / ("fits" + k + ".json"), clean(out))


if __name__ == "__main__":
    for k in cmd:
        qualify(k)
