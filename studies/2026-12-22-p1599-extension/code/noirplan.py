from shared import *
from chip import find_ccd, HOST


def select():
    sel = {}
    for r in sorted(
        load(R / "unused.json"),
        key=lambda r: (
            "_ls11." not in r["archive_filename"],
            "_v1." not in r["archive_filename"],
            r["archive_filename"],
        ),
    ):
        if (
            r["proc_type"] != "instcal"
            or r["instrument"] != "decam"
            or r["ifilter"][0] not in "grizY"
            or r["exposure"] < 10
        ):
            continue
        key = round(r["mjd"] * 86400)
        if key not in sel:
            sel[key] = r
    return sorted(sel.values(), key=lambda r: r["mjd"])


def one(r):
    k = r["md5sum"]
    try:
        h = load(
            fetch(
                "decam/" + k + ".json",
                HOST + "/api/header/" + k + "/",
                params={"format": "json"},
                timeout=55,
            )
        )
        hd = h[0]
        tm = Time(hd["DATE-OBS"]).mjd + hd["EXPTIME"] / 172800.0
        vec = coords(tm, W84)[:, 0]
        a, b = vec[0]
        chips = find_ccd(
            h,
            dict(
                ra_deg=a,
                dec_deg=b,
                operational_major_arcsec=0,
                alternate_radec_deg={"same": [a, b]},
            ),
            0,
        )
        print(
            hd["EXPNUM"],
            r["dateobs_center"],
            r["ifilter"][0],
            r["exposure"],
            len(chips),
            flush=True,
        )
        return dict(r, tm=tm, expnum=hd["EXPNUM"], pred=vec, chips=chips)
    except Exception as e:
        print(r["dateobs_center"], str(e)[:85], flush=True)
        return dict(r, error=str(e)[:100])


if __name__ == "__main__":
    system()
    ids = {}
    for f in sorted((cache / "decam").glob("*.json")):
        v = load(f)[0]
        if "EXPNUM" in v:
            ids[v["EXPNUM"]] = f.stem
    if "get" in cmd:
        sel = load(R / ("cohort.json" if "cohort" in cmd else "decam_plan.json"))[
            "jobs"
        ]

        def dl(r):
            key = r["md5sum"]
            try:
                hdu = r["chips"][0]["hdu"]
                f = fetch(
                    f"decam/{key}-{hdu}.fits",
                    HOST + "/api/retrieve/" + key + "/",
                    params={"hdus": "0," + str(hdu)},
                    timeout=130,
                )
                return dict(r, f=str(f.relative_to(W)))
            except Exception as e:
                return dict(r, error=str(e)[:130])

        save("decam_files", list(Pool(4).map(dl, sel)))
    else:
        out = []
        for r in Pool(4).map(one, select()):
            if "expnum" in r:
                r["old"] = ids.get(r["expnum"])
                ids[r["expnum"]] = r["md5sum"]
            out.append(r)
        save(
            "decam_plan",
            dict(
                rows=out, jobs=[r for r in out if r.get("chips") and not r.get("old")]
            ),
        )
