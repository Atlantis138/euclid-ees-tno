from forced import *


def subset(tag):
    a = load(R / ("new_" + tag + ".json"))
    rows = a["rows"]
    files = load(R / "refs_new.json")
    data = np.load(W / ("new_" + tag + ".npz"))
    red = np.array([r["band"] in "riz" for r in rows])
    t = np.array([int(r["mid"]) for r in rows])
    exps = {v["expnum"]: v["exposure"] for v in load(R / "cohort.json")["jobs"]}
    dur = np.array([exps[v["expnum"]] for v in rows])
    tests = {
        "all": red,
        "noEdge": red & (t != 56662),
        "long": red & (dur >= 60),
        "short": red & (dur < 60),
        "long2013": red & (dur >= 60) & (t > 56325),
    }
    tests.update({str(d): red & (t != d) for d in np.unique(t[red])})
    out = {}
    for k, use in tests.items():
        z, extra = summary(data["values"][use], data["ims"][use])
        out[k] = z
        if k in ["noEdge", "long", "long2013", "short", "all"]:
            print(tag, k, z["n"], round(z["score"], 3), z["tail"], flush=True)
            np.save(W / (tag + k + ".npy"), extra[0])
    return out


def edge():
    rows = load(R / "refs_new.json")
    r = next(v for v in rows if v["expnum"] == 271484)
    center = np.array(r["pred"][0])
    out = []
    for s in rows:
        if (
            s["band"] not in "riz"
            or abs(s["mid"] - r["mid"]) > 70
            or s["mid"] == r["mid"]
        ):
            continue
        with fits.open(W / s["f"]) as hd:
            h = hd[1].header
            w = WCS(h).celestial
            x, y = w.all_world2pix(*center, 0)
            if min(x, y, h["NAXIS1"] - x, h["NAXIS2"] - y) < 108:
                continue
            sl = np.s_[int(y) - 105 : int(y) + 106, int(x) - 105 : int(x) + 106]
            a = hd[1].section[sl].astype("f")
            stat = eval_one(
                a, w.slice(sl), center, [], np.clip(h.get("FWHM", 4), 3, 9) / 2.355, 1
            )
            if not isinstance(stat, str):
                out.append(
                    dict(expnum=s["expnum"], band=s["band"], score=stat[0]["score"])
                )
    return out


if __name__ == "__main__":
    save(
        "outlier",
        clean(
            dict(
                direct=subset("direct"),
                difference=subset("difference"),
                other_visits=edge(),
            )
        ),
    )
