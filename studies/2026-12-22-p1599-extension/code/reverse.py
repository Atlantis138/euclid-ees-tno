"""Evaluate the frozen grid winner at earlier epochs. No recentering."""

from rescan import *
from forced import xy


def early(ps):
    rng = np.random.default_rng(par["seed"])
    th = rng.uniform(0, 2 * np.pi, 1000)
    offs = np.vstack(
        (
            [0, 0],
            np.sqrt(rng.uniform(25, 80**2, len(th)))[:, None]
            * np.c_[np.cos(th), np.sin(th)],
        )
    )
    data = []
    out = []
    wts = []
    seen = set()
    for r in read("jobs_old"):
        if not r.get("files"):
            continue
        a = load(cache / "decam" / (r["md5sum"] + ".json"))[0]
        if a["EXPNUM"] in seen:
            continue
        seen.add(a["EXPNUM"])
        tm = Time(a["DATE-OBS"]).mjd + a["EXPTIME"] / 172800.0
        pred = coords(tm, W84, ps)[:, 0]
        samples = np.full((len(ps), len(offs)), np.nan)
        for f in r["files"]:
            with fits.open(cache / f) as h:
                head = h[1].header
                w = WCS(head).celestial
                loc = np.array([xy(w, c, offs) for c in pred])
                x, y = loc.reshape(-1, 2).T
                i = max(0, int(x.min()) - 100)
                j = max(0, int(y.min()) - 100)
                i1 = min(head["NAXIS1"], int(x.max()) + 100)
                j1 = min(head["NAXIS2"], int(y.max()) + 100)
                if i1 - i < 60 or j1 - j < 60:
                    continue
                sig = np.clip(head.get("FWHM", 4), 3, 9) / 2.355
                a1 = h[1].section[j:j1, i:i1].astype("f")
                v = at(
                    filt(a1, sig),
                    [loc[:, :, 1] - j, loc[:, :, 0] - i],
                    order=1,
                    cval=np.nan,
                )
                np.copyto(samples, v, where=np.isnan(samples))
        out.append(
            dict(
                expnum=a["EXPNUM"],
                mid=tm,
                band=r["ifilter"][0],
                values=samples[:, 0],
                pred=pred,
            )
        )
        data.append(samples)
        wts.append(par["weights"][r["ifilter"][0]])
    results = []
    for n, v in enumerate(np.array(data).transpose(1, 0, 2)):
        vals = rank(v, np.array(wts))
        count = np.isfinite(v).sum(0)
        ok = (count >= 0.7 * count[0]) & np.isfinite(vals)
        ok[0] = False
        use = np.flatnonzero(np.isfinite(v[:, 0]))
        q = dict(
            frames=count[0],
            days=len({int(out[i]["mid"]) for i in use}),
            score=vals[0],
            n=ok.sum(),
            tail=(1 + sum(vals[ok] >= vals[0])) / (1 + ok.sum()),
            positive=np.sum(v[:, 0] > 0),
        )
        results.append(q)
        print(n, q, flush=True)
    return dict(rows=out, fixed=results)


def run():
    d, x, y, ok = mesh()
    grid = load(R / "plane_result.json")
    sel = grid["peaks"][0]
    ids = load(R / "local_smooth.json")["cases"]
    ps = [np.array(sel["p"]), p0, np.array(ids["all"]["p"])]
    hs = list(csv.DictReader((old / "results/residuals2017.csv").open()))[:3]
    check = []
    for tag in ["Aug", "Nov18", "Oct", "Nov"]:
        t = load(R / ("sub_" + tag + ".json"))["direct"]["all"]["tm"]
        c = coords(t, ps=ps)[:, 0]
        z = dict(name=tag, mjd=t, sky=c, offset_to_retained=residual(c, c[[1]]))
        if tag == "Aug":
            z["CminusO"] = residual(
                c, np.array([[float(hs[0]["ra_deg"]), float(hs[0]["dec_deg"])]])
            )
        check.append(z)
        print(tag, z["offset_to_retained"][0], z.get("CminusO", []), flush=True)
    z = np.load(Path(os.environ.get("TMPGRID", W)) / "full.npy", mmap_mode="r")
    a = np.load(W / "plane.npz")
    total = a["scores"]
    count = a["coverage"]
    parts = a["parts"]
    ij = np.column_stack(np.where(ok))
    zn = np.linalg.solve(C2, p0[4:] - p[4:])
    closest = int(np.argmin((x[ij[:, 0]] - zn[0]) ** 2 + (y[ij[:, 1]] - zn[1]) ** 2))
    own = dict(
        z=zn,
        index=closest,
        score=total[closest],
        rank=int(np.sum(total > total[closest])) + 1,
        parts=parts[:, closest],
    )
    print("nearest", own, flush=True)
    group = np.array([r["group"] for r in d["imgs"]])
    weights = np.array([par["weights"][r["band"]] for r in d["imgs"]], dtype="f")
    drop = []
    for k in range(3):
        m = group != k
        val = np.full(len(total), -np.inf)
        for j in range(0, len(total), 40000):
            s = slice(j, j + 40000)
            val[s] = rank(np.array(z[:, s])[m], weights[m])
        val[count[np.arange(3) != k].min(0) < par["min_per_group"]] = -np.inf
        i = int(np.nanargmax(val))
        pt = [x[ij[i, 0]], y[ij[i, 1]]]
        q = profile_xy(pt)
        q.update(k=k, train=val[i], coverage=count[k, i], test=parts[k, i])
        drop.append(q)
        print("omitted", k, pt, q["train"], q["test"], flush=True)
    save(
        "reverse",
        clean(
            dict(
                positions=check,
                ranks=own,
                drop=drop,
                order=["grid maximum", "retained", "smooth local fit"],
                old=early(ps),
            )
        ),
    )


if __name__ == "__main__":
    run()
