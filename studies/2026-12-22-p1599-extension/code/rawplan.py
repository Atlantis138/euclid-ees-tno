from noirplan import *


def plan():
    z = next(
        r
        for r in load(R / "unused.json")
        if r["proc_type"] == "raw"
        and r["dateobs_center"].startswith("2012-09-23T05:26:21")
    )
    n = z["md5sum"]
    h = load(W / "supplement" / (n + ".json"))[0]
    mid = Time(h["DATE-OBS"]).mjd + h["EXPTIME"] / 172800.0
    ref = load(R / "refs_new.json")[1]
    assert ref["expnum"] == 135606 and h["EXPNUM"] == 135607
    raw = dict(
        id=n,
        mid=mid,
        pred=coords(mid, W84)[:, 0],
        expnum=135607,
        ref=ref["f"],
        ccd="S1",
        hdu=1,
        band="i",
    )
    items = load(R / "refs_ctrl.json")[:2]
    cs = []
    for r, k in zip(
        items, ["1987ab6581e79444cb586616427e0c7d", "062e3197d9f174aba0d9064e43c4eb76"]
    ):
        ccd = fits.getheader(cache / r["f"], 1)["EXTNAME"]
        cs.append(
            dict(
                id=k,
                mid=r["mid"],
                pred=r["pred"],
                expnum=r["expnum"],
                ref=r["f"],
                ccd=ccd,
                band="r",
            )
        )
    save("rawplan", clean(dict(controls=cs, raw=raw)))


def get(r):
    k = r["id"]
    try:
        h = load(
            fetch(
                "supplement/" + k + ".json",
                HOST + "/api/header/" + k + "/",
                params={"format": "json"},
                attempts=3,
                timeout=90,
            )
        )
        i = next(i for i, v in enumerate(h) if v.get("EXTNAME") == r["ccd"])
        assert h[0]["EXPNUM"] == r["expnum"]
        f = fetch(
            "raw/" + k + ".fits",
            HOST + "/api/retrieve/" + k + "/",
            params={"hdus": "0," + str(i)},
            attempts=3,
            timeout=135,
        )
        return dict(r, path=str(f.relative_to(W)), hdu=i)
    except Exception as e:
        return dict(r, error=str(e)[:130])


if __name__ == "__main__":
    if "get" in cmd:
        js = load(R / "rawplan.json")
        save("rawfiles", list(Pool(3).map(get, js["controls"] + [js["raw"]])))
    else:
        plan()
