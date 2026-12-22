"""All unused DECam visits in the cached NOIRLab observation index, at the frozen maximum."""

from peak import *
from chip import find_ccd, HOST
from collections import Counter
import warnings

warnings.filterwarnings("ignore")


def plan():
    times = np.arange(55900, 61460, 2)
    pred = predict([peak()], Time(times, format="mjd"), W84)[0]
    T = CubicSpline(times, pred)
    seen = {
        r["dateobs_center"]
        for tag in ["recent", "validation"]
        for r in read("jobs_" + tag)
    }
    old = {
        r["dateobs_center"]
        for tag in ["old", "late"]
        for r in read("jobs_" + tag)
        if r.get("files")
    }
    outer = {q["id"] for q in load(R / "outer_jobs.json")}
    rows = {}
    for f in sorted((W / "other").glob("20??.json")):
        for r in sorted(load(f)[1:], key=lambda r: r["archive_filename"]):
            d = r["dateobs_center"]
            if (
                not d
                or d in seen
                or r["proposal"] == "2022B-926258"
                or not r["exposure"]
                or r["exposure"] < 10
                or not r["ifilter"]
                or r["ifilter"][0] not in "grizY"
            ):
                continue
            tm = (
                float(np.datetime64(d.rstrip("Z"), "ms").astype(int)) / 86400000 + 40587
            )
            center = T(tm)
            sep = np.linalg.norm(
                (center - [r["ra_center"], r["dec_center"]]) * [0.994, 1]
            )
            if sep < 1.2:
                rows[d] = dict(
                    r,
                    mjd=tm,
                    sky=center,
                    previous=d in old or r["md5sum"] in outer,
                    sep=sep,
                )
    return [rows[k] for k in sorted(rows)]


def examine(r):
    key = r["md5sum"]
    try:
        p = W / ("decam/" + key + ".json")
        if not p.exists():
            p = query(
                "headers/" + key + ".json",
                HOST + "/api/header/" + key + "/",
                params={"format": "json"},
                timeout=80,
            )
        a, b = r["sky"]
        chips = find_ccd(
            load(p),
            dict(
                ra_deg=a,
                dec_deg=b,
                operational_major_arcsec=0,
                alternate_radec_deg={"a": [a, b]},
            ),
            0,
        )
        files = []
        for j in chips:
            name = key + "-" + str(j["hdu"]) + ".fits"
            p = W / ("decam/" + name)
            if not p.exists():
                p = query(
                    "outer/" + name,
                    HOST + "/api/retrieve/" + key + "/",
                    params={"hdus": "0," + str(j["hdu"])},
                    timeout=100,
                )
            files.append(str(p.relative_to(W)))
        return dict(r, chips=chips, files=files)
    except Exception as e:
        return dict(r, error=str(e)[:150])


if __name__ == "__main__":
    a = plan()
    print(len(a), Counter(r["ifilter"][0] for r in a), flush=True)
    out = []
    for r in Pool(4).map(examine, a):
        out.append(r)
        if r.get("files") or r.get("error"):
            print(
                r["caldat"],
                r["ifilter"][0],
                r["exposure"],
                r["previous"],
                r.get("error", ""),
                flush=True,
            )
        save("opportunities", out)
