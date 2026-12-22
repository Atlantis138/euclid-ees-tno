"""Retrospective search with the provisional 2017 point. All seasons in this scan are training."""

import extension as ex
from orbits import *
from multiprocessing import get_context


def profile17():
    base = load(O / "orbits.json")["2017_None_0.08"]
    gr = early_groups()
    p = np.array(base["p"])
    cov6 = np.array(base["cov"])
    sd = cov6[4, 4] ** 0.5
    rows = []
    for i in range(-43, 44):
        s = i * 0.08
        fixed = p + cov6[4] / sd * s
        mask = np.arange(6) != 4

        def cost(x):
            a = fixed.copy()
            a[mask] = x
            return np.concatenate(
                [short(a)] + [(residual(fn(a), q) / sig).ravel() for fn, q, sig in gr]
            )

        fit = least_squares(cost, fixed[mask], x_scale="jac", jac="3-point")
        fixed[mask] = fit.x
        rows.append(dict(s=s, p=fixed, chi2=fit.fun @ fit.fun, ok=fit.success))
    dump(O / "region17.json", rows)
    return rows


def frame(r):
    if r.get("files"):
        ex.frame(r, folder="post")


def run(tag):
    if not (O / "region17.json").is_file():
        profile17()
    ex.params = np.array([v["p"] for v in load(O / "region17.json")])
    system()
    if tag != "combine":
        jobs = load(O / ("jobs_" + tag + ".json"))
        with get_context("fork").Pool(2) as p:
            list(p.imap(frame, jobs))
        return
    data = []
    rows = []
    group = []
    for tag in ("recent", "validation"):
        for r in load(O / ("jobs_" + tag + ".json")):
            if not r.get("files"):
                continue
            z = np.load(W / ("post/" + r["md5sum"] + ".npz"))["scores"]
            if not np.isfinite(z).any():
                continue
            rows.append(r)
            data.append(z)
            group.append(2 if tag == "validation" else int(r["caldat"] >= "2023"))
    Z = np.array(data)
    score = ex.score(rows, Z)
    season = []
    cnt = []
    for j in range(3):
        sel = np.array(group) == j
        q = Z[sel]
        season.append(ex.score([r for i, r in enumerate(rows) if sel[i]], q))
        cnt.append(np.isfinite(q).sum(0))
    counts = np.array(cnt)
    season = np.array(season)
    ok = (counts.min(0) >= 10) & (np.isfinite(score)) & (np.isfinite(season).all(0))
    good = (
        ok & (score >= 7) & (season.min(0) >= 3) & ((Z > 0).sum(0) * 2 > counts.sum(0))
    )
    statistic = np.where(ok, score, np.nan)
    peaks = np.nanmax(statistic, axis=1)
    i = np.nanargmax(
        np.where(good[0], score[0], np.nan) if good[0].any() else statistic[0]
    )
    n = np.isfinite(peaks[1:]).sum()
    tail = (1 + (peaks[1:] >= score[0, i]).sum()) / (1 + n)
    out = dict(
        n=len(rows),
        n_control=n,
        tail=tail,
        gate=good[0, i],
        passes=bool(good[0, i] and n >= 500 and tail < 0.01),
        best=i,
        score=score[0, i],
        seasons=season[:, 0, i],
        count=counts[:, 0, i],
        grid=ex.grid,
        all=score[0],
        curves=season[:, 0],
        coverage=counts[:, 0],
        maxima=peaks,
        per_frame=Z[:, 0, i],
        keys=[r["md5sum"] for r in rows],
    )
    dump(O / "post.json", clean(out))
    print(i, score[0, i], out["seasons"], out["count"], n, tail, flush=True)


if __name__ == "__main__":
    for tag in cmd:
        run(tag)
