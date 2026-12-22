"""Sensitivity at the locked positions. Never reselect from quality-filtered scores."""

from forced import *
from consensus import stack
from joint import allrows, rank


def inventory(tag):
    return {
        q["expnum"]: q
        for k in ["dq_" + tag, "rematch"]
        for q in load(R / (k + ".json"))
        if q["stage"] == tag
    }


def stats(tag, qual):
    out = {}
    for suffix in ["direct", "difference"]:
        k = tag + "_" + suffix
        rows = load(R / (k + ".json"))["rows"]
        a = np.load(W / (k + ".npz"))
        keep = np.array(
            [
                qual[r["expnum"]].get("passes", False) and r["band"] in "riz"
                for r in rows
            ]
        )
        split = (
            np.arange(len(rows)) < len(rows) // 2
            if tag == "ctrl"
            else np.array([r["mid"] < Time("2013-11-01").mjd for r in rows])
        )
        res = {}
        for name, m in [
            ("all", keep),
            ("early", keep & split),
            ("late", keep & ~split),
        ]:
            s, _ = summary(a["values"][m], a["ims"][m], tag == "ctrl")
            res[name] = s
            if tag == "ctrl" and name == "all":
                assert s["score"] >= 7 and s["peak_distance"] <= 0.60
        out[suffix] = res
    return out


def oldstats(qual):
    ex = load(R / "stats_prior.json")["expnum"]
    rows = [
        r
        for r in load(R / "dec_prior.json")
        if r["source"] != "late" and r["expnum"] in ex
    ]
    assert len(rows) == 121
    keep = np.array([qual[r["expnum"]].get("passes", False) for r in rows])
    early = np.array([r["source"] == "old" for r in rows])
    held = np.array(
        [Time("2017-02-01").mjd <= r["mid"] < Time("2018-02-01").mjd for r in rows]
    )
    out = {}
    for name, field in [("raw", "response"), ("diff", "dresponse")]:
        v = np.stack([np.load(W / "meas" / f"{r['expnum']}.npz")[name] for r in rows])
        amp = np.array([r[field] for r in rows])
        w = np.minimum(amp, 3 * np.median(amp))
        res = {}
        for k, use in [
            ("all", keep),
            ("early", keep & early),
            ("recent", keep & ~early),
            ("no17", keep & ~held),
        ]:
            z = stack(v[use], w[use])
            ok = (np.isfinite(v[use]).sum(0) >= 0.7 * use.sum()) & np.isfinite(z)
            ok[0] = False
            res[k] = dict(
                n=use.sum(),
                score=(z[0] - np.median(z[ok])) / mad(z[ok]),
                exceed=np.sum(z[ok] >= z[0]),
                n_blank=ok.sum(),
            )
        out[name] = res
    return out


def checkjoint(qual):
    peak = load(R / "joint.json")["joint"]
    d, x, y, allowed, rows, g, w, z = allrows()
    i = peak["id"]
    checks = []
    keep = np.zeros(len(rows), bool)
    dates = np.array([int(r["mid"]) for r in rows])
    for l, r in enumerate(rows):
        if not np.isfinite(z[l, i]):
            continue
        q = qual.get(r["expnum"])
        rec = dict(
            expnum=r["expnum"],
            date=Time(r["mid"], format="mjd").isot,
            group=g[l],
            value=z[l, i],
        )
        if not q or not q.get("key") or q["file"] not in r["files"]:
            checks.append(dict(rec, status="unverified"))
            continue
        h = fits.getheader(cache / q["file"], 1)
        loc = track(Time([r["mid"]], format="mjd"), W84)(peak["p"])
        xx, yy = WCS(h).celestial.all_world2pix(loc, 0)[0]
        u, v = int(round(xx)), int(round(yy))
        edge = min(xx, yy, h["NAXIS1"] - 1 - xx, h["NAXIS2"] - 1 - yy)
        hdu = int(q["file"].split("-")[-1].split(".")[0])
        dq = W / "dq" / f"{q['key']}-{hdu}.fits"
        with fits.open(dq) as f:
            assert (
                f[0].header["EXPNUM"] == r["expnum"]
                and f[1].header["EXTNAME"] == h["EXTNAME"]
            )
            a = f[1].section[v - 2 : v + 3, u - 2 : u + 3]
        keep[l] = edge > 16 and a.shape == (5, 5) and not np.any(a)
        checks.append(
            dict(
                rec,
                status="pass" if keep[l] else "flag",
                file=q["file"],
                edge=edge,
                pixel=[u, v],
                flags=np.unique(a),
            )
        )
    out = {}
    for k, use in [
        ("train", g < 4),
        ("early", g == 3),
        ("held", g == 4),
        ("held_without_Aug22", (g == 4) & (dates != int(Time("2017-08-22").mjd))),
    ] + [(str(j), g == j) for j in range(3)]:
        m = keep & use
        out[k] = dict(
            n=m.sum(),
            dates=len(np.unique(dates[m])),
            positive=np.sum(z[m, i] > 0),
            score=rank(z[m, i : i + 1], w[m])[0],
        )
    return dict(stats=out, checks=checks)


if __name__ == "__main__":
    data = {}
    for tag in ["ctrl", "new", "prior"]:
        qual = inventory(tag)
        out = dict(
            n=len(qual),
            missing=[i for i, v in qual.items() if "error" in v],
            flagged=[i for i, v in qual.items() if v.get("passes") == False],
        )
        out.update(stats=oldstats(qual) if tag == "prior" else stats(tag, qual))
        data[tag] = out
        print(
            tag,
            out["missing"],
            out["flagged"],
            [
                (k, [(j, q["n"], round(q["score"], 3)) for j, q in v.items()])
                for k, v in out["stats"].items()
            ],
            flush=True,
        )
    data["joint"] = checkjoint(qual)
    print(data["joint"]["stats"], flush=True)
    print([v for v in data["joint"]["checks"] if v["status"] != "pass"])
    save("quality", clean(data))
