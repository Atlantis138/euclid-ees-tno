"""Lookup bad-pixel flags, raw CCD and unretrieved ancillary headers."""

from noirplan import *


def header(key):
    return load(
        fetch(
            "supplement/" + key + ".json",
            HOST + "/api/header/" + key + "/",
            params={"format": "json"},
            attempts=3,
            timeout=85,
        )
    )


def one_more(r):
    try:
        a = header(r["md5sum"])
        tm = Time(a[0]["DATE-OBS"]).mjd + a[0]["EXPTIME"] / 172800
        c = coords(tm, W84)[0, 0]
        chips = find_ccd(
            a,
            dict(
                ra_deg=c[0],
                dec_deg=c[1],
                operational_major_arcsec=0,
                alternate_radec_deg={"c": c},
            ),
            0,
        )
        return dict(r, expnum=a[0].get("EXPNUM"), chips=chips, pred=c)
    except Exception as e:
        return dict(r, error=str(e)[:105])


def dq():
    r = next(r for r in load(R / "cohort.json")["jobs"] if r["expnum"] == 271484)
    q = dict(
        outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proc_type prod_type".split(),
        search=[
            ["caldat", r["caldat"], r["caldat"]],
            ["instrument", "decam"],
            ["proc_type", "instcal"],
            ["prod_type", "dqmask"],
            ["obs_type", "object"],
        ],
    )
    try:
        f = fetch(
            "supplement/dq.json",
            HOST + "/api/adv_search/find/",
            post=q,
            params={"limit": 0},
            timeout=100,
        )
        jobs = [
            v
            for v in load(f)[1:]
            if v["archive_filename"] == r["archive_filename"].replace("_ooi_", "_ood_")
            or "140105_005034_ood_z_v1" in v["archive_filename"]
        ]
        print("mask choices", jobs, flush=True)
        if not jobs:
            return dict(count=len(load(f)) - 1, match=[])
        k = jobs[0]["md5sum"]
        ch = r["chips"][0]
        path = fetch(
            "supplement/edge.fits",
            HOST + "/api/retrieve/" + k + "/",
            params={"hdus": "0," + str(ch["hdu"])},
            timeout=120,
        )
        a, h = fits.getdata(path, 1, header=True)
        assert h["EXTNAME"] == ch["ccd"]
        x, y = int(round(ch["x"])), int(round(ch["y"]))
        return dict(job=jobs[0], values=a[y - 5 : y + 6, x - 7 :], center=a[y, x])
    except Exception as e:
        return dict(error=str(e)[:100])


if __name__ == "__main__":
    jobs = [r for r in load(R / "decam_plan.json")["rows"] if "error" in r]
    raw = next(
        r
        for r in load(R / "unused.json")
        if r["proc_type"] == "raw"
        and r["dateobs_center"].startswith("2012-09-23T05:26:21")
    )
    with Pool(4) as pool:
        a = pool.submit(dq)
        other = list(pool.map(one_more, [raw, *jobs]))
        print(
            [(r.get("expnum"), r.get("chips"), r.get("error")) for r in other],
            flush=True,
        )
        save("issues", dict(mask=a.result(), headers=other))
