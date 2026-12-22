"""Fetch eligible outer DECam science HDUs absent from the previous analysis."""

from common import *
from astropy.io import fits
from astropy.time import Time
from collections import Counter
import warnings

warnings.filterwarnings("ignore")


def jobs():
    known = {r["product"] for r in read("MANIFEST")["requests"] if "sha256" in r}
    result = []
    sky = load(R / "unexamined.json") + [
        r for tag in ["old", "recent", "validation"] for r in read("jobs_" + tag)
    ]
    tel = {r["md5sum"]: r for r in sky}
    items = load(R / "chips.json")
    assert len(items) == len(sky)
    for r in items:
        if (
            "error" in r
            or r["band"] not in "griz"
            or r["caldat"][:4] not in "2014 2015 2016 2017 2018 2022 2023 2024".split()
        ):
            continue
        for j in r["chips"]:
            if j["min_s"] > 2 or j["max_s"] < -2 or j["best"] <= 0:
                continue
            fn = r["id"] + "-" + str(j["hdu"]) + ".fits"
            if "decam/" + fn in known:
                continue
            item = tel[r["id"]]
            result.append(
                dict(
                    id=r["id"],
                    band=r["band"],
                    file="outer/" + fn,
                    hdu=j["hdu"],
                    mjd=item["mjd"],
                    prior=r["prior"],
                    s_range=[j["min_s"], j["max_s"]],
                )
            )
    return sorted(result, key=lambda r: r["mjd"])


def download(r):
    try:
        f = query(
            r["file"],
            "https://astroarchive.noirlab.edu/api/retrieve/" + r["id"] + "/",
            params={"hdus": "0," + str(r["hdu"])},
            timeout=130,
        )
        with fits.open(f) as hd:
            h = hd[0].header
            mjd = Time(h["DATE-OBS"]).mjd + h["EXPTIME"] / 172800.0
            return dict(
                r, actual=mjd, exposure=h["EXPTIME"], ext=hd[1].header["EXTNAME"]
            )
    except Exception as e:
        return dict(r, error=str(e)[:120])


if __name__ == "__main__":
    plan = jobs()
    days = sorted({int(r["mjd"]) for r in plan})
    for r in plan:
        r["half"] = days.index(int(r["mjd"])) % 2
    print(len(plan), len(days), Counter(r["band"] for r in plan), flush=True)
    save("outer_plan", plan)
    out = []
    for row in Pool(6).map(download, plan):
        out.append(row)
        print(len(out), row.get("error", row["file"]), flush=True)
        save("outer_jobs", out)
