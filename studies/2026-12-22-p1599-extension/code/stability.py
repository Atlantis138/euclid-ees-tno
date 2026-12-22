"""Date deletion and date bootstrap, with every optimization repeated across the full grid."""

from joint import *


def stability():
    d, x, y, ok, rows, group, w, z = allrows()
    held = group == 4
    days, idx = np.unique([int(r["mid"]) for r in rows], return_inverse=True)
    training = np.unique(idx[~held])
    rng = np.random.default_rng(par["seed"])
    # Singleton controls cannot test date dispersion. Check matrix scoring against exact ranking.
    rep = np.ones((1 + len(training) + 300, len(days)), dtype="f")
    rep[1 + np.arange(len(training)), training] = 0
    rep[:, np.unique(idx[held])] = 0
    for k in range(4):
        ids = np.unique(idx[group == k])
        rep[1 + len(training) :, ids] = rng.multinomial(
            len(ids), np.ones(len(ids)) / len(ids), size=300
        )
    rep = rep[:, idx]
    rep[:, held] = 0
    maxima = np.full(len(rep), -np.inf)
    maxidx = np.zeros(len(rep), int)
    old = np.load(W / "rank_joint.npy")
    for j in range(0, z.shape[1], 16000):
        s = slice(j, j + 16000)
        a = z[:, s]
        numer = np.nan_to_num(np.clip(a, -par["clip"], par["clip"])) * w[:, None]
        denom = np.isfinite(a) * (w[:, None] ** 2)
        zz = (rep @ numer) / np.sqrt(rep @ denom)
        zz[:, ~np.isfinite(old[s])] = -np.inf
        if j == 0:
            np.testing.assert_allclose(zz[0], old[s], atol=1.0e-5)
        top = zz.argmax(1)
        val = zz[np.arange(len(zz)), top]
        take = val > maxima
        maxima[take] = val[take]
        maxidx[take] = j + top[take]
    assert maxidx[0] == load(R / "joint.json")["joint"]["id"]
    xp, yp = np.where(ok)
    xy = np.c_[x[xp[maxidx]], y[yp[maxidx]]]
    a = interp([v["a"] for v in d["nodes"]])(*xy.T, grid=False)
    row = next(csv.DictReader((oldpath() / "results/residuals2017.csv").open()))
    fn = track(Time([row["time_utc"]]))
    cc = np.array([[float(row["ra_deg"]), float(row["dec_deg"])]])
    res = residual(np.vstack([fn(v["p"]) for v in d["nodes"]]), cc)
    dr = np.array([interp(v)(*xy.T, grid=False) for v in res.T]).T
    miss = np.linalg.norm(dr, axis=1)
    out = {}
    for k, s in [
        ("full", slice(0, 1)),
        ("jack", slice(1, len(training) + 1)),
        ("boot", slice(len(training) + 1, None)),
    ]:
        v = miss[s]
        q = a[s]
        close = v < 1
        o = dict(
            n=len(v),
            within1=close.sum(),
            within5=(v < 5).sum(),
            unique=len(set(maxidx[s])),
            a_percentiles=np.percentile(q, [0, 16, 50, 84, 100]),
            miss_percentiles=np.percentile(v, [0, 16, 50, 84, 100]),
        )
        print(k, o, flush=True)
        out[k] = dict(
            o,
            selected=maxidx[s],
            z=xy[s],
            score=maxima[s],
            a=q,
            miss=v,
            en=dr[s],
            omitted=days[training] if k == "jack" else None,
        )
    save("stability", clean(out))


def oldpath():
    return here.parent / config["prior"]


if __name__ == "__main__":
    stability()
