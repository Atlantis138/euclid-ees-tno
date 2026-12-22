"""Unexamined DECam WCS coverage, optional external TAP boxes."""

from common import *
from fit import *
from chip import HOST, find_ccd
from survey import paths
import csv, warnings

warnings.filterwarnings("ignore")


def project(r):
    key = r["md5sum"]
    try:
        pth = W / ("decam/" + key + ".json")
        if not pth.exists():
            pth = query(
                "headers/" + key + ".json",
                HOST + "/api/header/" + key + "/",
                params={"format": "json"},
                timeout=70,
            )
        h = load(pth)
        t = Time([r["mjd"]], format="mjd")
        fn = track(t, W84)
        from astropy.wcs import WCS

        pr = np.array([fn(j["p"])[0] for j in curve])
        extent = np.linalg.norm(pr - pr[43], axis=1).max() * 3600
        a, b = pr[43]
        ls = find_ccd(
            h,
            dict(
                ra_deg=a,
                dec_deg=b,
                operational_major_arcsec=extent,
                alternate_radec_deg={"nom": [a, b]},
            ),
            100,
        )
        chips = []
        for j in ls:
            m = h[j["hdu"]]
            w = WCS(m).celestial
            xy = w.all_world2pix(pr, 0, quiet=True)
            x, y = xy.T
            distances = (
                np.min([x, y, m["NAXIS1"] - 1 - x, m["NAXIS2"] - 1 - y], axis=0) * 0.263
            )
            sel = np.flatnonzero(distances >= -18)
            if len(sel):
                chips.append(
                    dict(
                        hdu=j["hdu"],
                        ccd=j["ccd"],
                        min_s=curve[sel[0]]["s"],
                        max_s=curve[sel[-1]]["s"],
                        best=distances.max(),
                        nominal=distances[43],
                    )
                )
        return dict(
            id=key,
            caldat=r["caldat"],
            band=r["ifilter"][0],
            exposure=r["exposure"],
            chips=chips,
        )
    except Exception as e:
        return dict(id=key, error=str(e)[:150])


def coverage():
    new = load(R / "unexamined.json")
    previous = [
        j for tag in ["old", "recent", "validation"] for j in read("jobs_" + tag)
    ]
    rows = []
    for i, r in enumerate(Pool(5).map(project, new + previous)):
        r["prior"] = i >= len(new)
        rows.append(r)
        if (not r["prior"] and r.get("chips")) or "error" in r:
            print(str(r)[:190], flush=True)
        save("chips", rows)


def ext(y):
    t = Time([f"{y}-01-01", f"{y+1}-01-01"]).mjd
    lo, hi = map(int, t)
    xy = T(np.arange(lo, hi, 2))
    a, b = xy.min((0, 1)) - 1.3
    c, d = xy.max((0, 1)) + 1.3
    op = "OR" if a % 360 > c % 360 else "AND"
    bounds = (
        f"dec BETWEEN {b:.4f} AND {d:.4f} AND (ra>={a%360:.4f} {op} ra<={c%360:.4f})"
    )
    qry = (
        f"SELECT TOP 30000 dp_id,instrument,ra,dec,mjd_obs,exposure,filter_path FROM dbo.raw WHERE mjd_obs BETWEEN {lo} AND {hi} AND dp_cat='SCIENCE' AND dp_tech LIKE 'IMAGE%' AND exposure>=30 AND "
        + bounds
    )
    try:
        f = query(
            "eso/" + str(y) + ".csv",
            "https://archive.eso.org/tap_obs/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=qry),
            timeout=85,
            attempts=2,
        )
        rows = list(csv.DictReader(f.open()))
        keep = []
        for row in rows:
            sky = T(float(row["mjd_obs"]))
            p = sky - [float(row["ra"]), float(row["dec"])]
            p[:, 0] = (p[:, 0] + 180) % 360 - 180
            sep = np.linalg.norm(p * [0.994, 1], axis=1)
            if sep.min() < 1.3:
                keep.append(dict(row, closest=sep.min(), nominal=sep[43]))
        print(y, len(rows), len(keep), flush=True)
        return dict(year=y, n=len(rows), items=keep)
    except Exception as e:
        print(str(e)[:80], flush=True)
        return dict(year=y, error=str(e)[:100])


if __name__ == "__main__":
    curve = [j for j in read("profile") if j["el"][0] > 0]
    if "eso" in cmd:
        T = paths(51000, 61500)
        rows = []
        for item in Pool(3).map(ext, range(2026, 1999, -1)):
            rows.append(item)
            save("eso", rows)
            if len(rows) == 3 and all("error" in item for item in rows):
                break
    else:
        coverage()
