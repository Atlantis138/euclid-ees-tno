"""Close the meridian gap. Include other NOIRLab optical instruments and processing stages."""

from shared import *


def query(spec):
    lo, hi, y0, y1, instr = spec
    try:
        q = dict(
            outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proposal proc_type prod_type OBJECT caldat release_date seeing instrument".split(),
            search=[
                ["caldat", str(y0) + "-01-01", str(y1) + "-12-31"],
                ["ra_center", lo, hi],
                ["dec_center", -10, 11],
                ["obs_type", "object"],
            ],
        )
        if instr:
            q["search"].append(["instrument", instr])
        if instr == "decam" and lo == 0:
            q["search"].append(["proc_type", "raw"])
        else:
            q["search"].append(["prod_type", "image"])
        f = fetch(
            "noir/" + "_".join(map(str, spec)) + ".json",
            "https://astroarchive.noirlab.edu/api/adv_search/find/",
            params={"limit": 0},
            post=q,
            timeout=90,
            attempts=3,
        )
        print(spec, len(load(f)) - 1, flush=True)
        return load(f)[1:]
    except Exception as e:
        print(spec, str(e)[:140], flush=True)
        return []


def date(s):
    return np.datetime64(s.rstrip("Z"), "ms").astype(int) / 86400000.0 + 40587.0


def sel(rows, T):
    for r in rows:
        try:
            if not r.get("exposure") or r["exposure"] < 10 or not r["dateobs_center"]:
                continue
            t = date(r["dateobs_center"])
            pred = T(t)
            d = pred - [r["ra_center"], r["dec_center"]]
            d[0] = (d[0] + 180) % 360 - 180
            dist = np.linalg.norm(d * [0.993, 1])
            if dist > 1.18:
                continue
            yield {k: v for k, v in r.items() if ":" not in k} | dict(
                mjd=t, sky=pred, dist=dist
            )
        except Exception:
            continue


def inventory(extra):
    T = approx(site=W84)
    used = [
        r["mjd"]
        for tag in ["old", "recent", "validation", "late"]
        for r in read("jobs_" + tag)
    ]
    used += [r["mjd"] for r in read("spare_plan")] + [
        r["mjd"] for r in read("aux_target")["jobs"]
    ]
    used += [
        r["mjd"]
        for r in load(P / "results/noir.json")
        if r["OBJECT"] == "P5_color" and r["ifilter"][0] in "ri"
    ]
    rows = [
        dict(r, instrument="decam")
        for f in sorted((cache / "other").glob("20??.json"))
        for r in load(f)[1:]
    ]
    allr = list(sel(rows + extra, T))
    out = []
    for r in sorted(allr, key=lambda x: x["mjd"]):
        if np.min(abs(r["mjd"] - np.array(used))) < 10 / 86400:
            continue
        out.append(r)
    print(
        len(allr),
        len(out),
        Counter(
            (r["instrument"], r["proc_type"], r["proposal"]) for r in out
        ).most_common(28),
    )
    save("unused", out)


if __name__ == "__main__":
    specs = (
        [(350, 360, y, y + 1, "") for y in range(2006, 2016, 2)]
        + [(320, 360, 1995, 2005, "")]
        + [(0, 20, y, y, "decam") for y in range(2012, 2027)]
    )
    specs += [
        (0, 20, 2005, 2026, k)
        for k in ["mosaic3", "mosaic_1_1", "mosaic_2", "mosaic_1", "90prime"]
    ]
    extra = []
    if "full" in cmd:
        for a in Pool(4).map(query, specs):
            extra.extend(a)
    inventory(extra)
