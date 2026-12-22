"""Post-hoc plane, excluding the entire 2017 season from both rankings."""

import rescan as rs
from rescan import *

tmp = Path(os.environ.get("TMPGRID", W))


def older():
    d, x, y, ok = mesh()
    rs.x, rs.y, rs.ok = x, y, ok
    js = []
    seen = set()
    for r in read("jobs_old"):
        if not r.get("files"):
            continue
        h = load(cache / "decam" / (r["md5sum"] + ".json"))[0]
        tm = Time(h["DATE-OBS"]).mjd + h["EXPTIME"] / 172800
        if h["EXPNUM"] in seen:
            continue
        seen.add(h["EXPNUM"])
        g = 4 if Time("2017-02-01").mjd <= tm < Time("2018-02-01").mjd else 3
        fn = track(Time([tm], format="mjd"), W84)
        pos = np.vstack([fn(q["p"]) for q in d["nodes"]])
        js.append(
            dict(
                id=r["md5sum"],
                files=r["files"],
                mid=tm,
                group=g,
                expnum=h["EXPNUM"],
                band=r["ifilter"][0],
                pos=pos,
            )
        )
    save("plane_old", js)
    z = np.zeros((len(js), ok.sum()), "f")
    with Pool(3) as pool:
        for i, v in enumerate(pool.map(science, js)):
            z[i] = v
            if i % 10 == 0:
                print("frame", i, flush=True)
    np.save(tmp / "early.npy", z)


def allrows():
    d, x, y, ok = mesh()
    rows = d["imgs"] + load(R / "plane_old.json")
    assert len({r["expnum"] for r in rows}) == len(rows)
    group = np.array([r["group"] for r in rows])
    weights = np.array([par["weights"][r["band"]] for r in rows], dtype="f")
    z = np.concatenate(
        [np.load(tmp / (k + ".npy"), mmap_mode="r") for k in ["full", "early"]]
    )
    return d, x, y, ok, rows, group, weights, z


def searchall():
    d, x, y, ok, rows, group, w, z = allrows()
    rng = np.random.default_rng(par["seed"])
    pos = np.column_stack(np.where(ok))
    out = {}
    for k, mask in [("old", group == 3), ("joint", group < 4)]:
        days, idx = np.unique(
            [int(r["mid"]) for r, keep in zip(rows, mask) if keep], return_inverse=True
        )
        signs = rng.choice([-1, 1], (500, len(days))).astype("f")
        peaks = np.full(len(signs), -np.inf)
        val = np.full(len(pos), -np.inf, dtype="f")
        for j in range(0, len(pos), 30000):
            s = slice(j, j + 30000)
            a = z[:, s][mask]
            gg = group[mask]
            use = np.isfinite(a[gg == 3]).sum(0) >= 10
            if k == "joint":
                for g in range(3):
                    use &= np.isfinite(a[gg == g]).sum(0) >= par["min_per_group"]
            v = rank(a, w[mask])
            v[~use] = -np.inf
            val[s] = v
            b = np.nan_to_num(np.clip(a, -par["clip"], par["clip"])) * w[mask, None]
            b /= np.sqrt(np.sum(np.isfinite(a) * w[mask, None] ** 2, 0))
            r = signs[:, idx] @ b
            r[:, ~use] = -np.inf
            peaks = np.maximum(peaks, r.max(1))
        ties = np.flatnonzero(val == np.nanmax(val))
        u = z[:, ties][mask]
        raw = np.nansum(u * w[mask, None], 0) / np.sqrt(
            np.sum(np.isfinite(u) * w[mask, None] ** 2, 0)
        )
        i = ties[np.nanargmax(raw)]
        pt = [x[pos[i, 0]], y[pos[i, 1]]]
        q = profile_xy(pt)
        parts = {
            int(g): rank(z[group == g, i : i + 1], w[group == g])[0]
            for g in np.unique(group[mask])
        }
        q.update(
            id=i,
            stage=k,
            ntied=len(ties),
            score=val[i],
            subscores=parts,
            coverage=np.isfinite(z[mask, i]).sum(),
            n_valid=np.isfinite(val).sum(),
            peaks=peaks,
            tail=(1 + np.sum(peaks >= val[i])) / (1 + len(peaks)),
        )
        print(k, pt, "a", q["a"], q["score"], parts, q["tail"], flush=True)
        out[k] = q
        np.save(W / ("rank_" + k + ".npy"), val)
    save("joint", clean(out))


if __name__ == "__main__":
    if "build" in cmd:
        older()
    searchall()
