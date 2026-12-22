"""Verify physical DQ plane by filename, exposure ID, CCD and shape before evaluating."""

from noirplan import *


def inventory(y):
    q = dict(
        outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proc_type prod_type".split(),
        search=[
            ["caldat", str(y) + "-01-01", str(y) + "-12-31"],
            ["instrument", "decam"],
            ["proc_type", "instcal"],
            ["prod_type", "dqmask"],
            ["obs_type", "object"],
            ["dec_center", -3, 10],
        ],
    )
    if y >= 2015:
        q["search"].append(["ra_center", 0, 21])
    try:
        f = fetch(
            "dq/" + str(y) + ".json",
            HOST + "/api/adv_search/find/",
            post=q,
            params={"limit": 0},
            timeout=100,
            attempts=3,
        )
        print(y, len(load(f)) - 1, flush=True)
        return load(f)[1:]
    except Exception as e:
        print(y, str(e)[:110], flush=True)
        return []


def request(job):
    stage, r = job
    id = r["id"]
    f = (W if stage == "new" else cache) / r["f"]
    h = fits.getheader(f, 1)
    hd = fits.getheader(f)
    c = np.array(r["pred"][0])
    x, y = WCS(h).celestial.all_world2pix(c[None], 0)[0]
    i, j = int(round(x)), int(round(y))
    edge = min(x, y, h["NAXIS1"] - 1 - x, h["NAXIS2"] - 1 - y)
    rec = dict(
        stage=stage,
        expnum=r["expnum"],
        file=r["f"],
        ccd=h["EXTNAME"],
        pixel=[i, j],
        edge=edge,
    )
    try:
        name = names[id].replace("_ooi_", "_ood_")
        if name not in lookup:
            raise ValueError("no same-version DQ")
        entry = lookup[name]
        k = entry["md5sum"]
        hdu = int(r["f"].split("-")[-1].split(".")[0])
        if r["expnum"] == 271484:
            mask = W / "supplement/edge.fits"
        else:
            mask = fetch(
                f"dq/{k}-{hdu}.fits",
                HOST + "/api/retrieve/" + k + "/",
                params={"hdus": f"0,{hdu}"},
                timeout=90,
                attempts=3,
            )
        dq, h1 = fits.getdata(mask, 1, header=True)
        assert (
            fits.getheader(mask)["EXPNUM"] == hd["EXPNUM"]
            and h1["EXTNAME"] == h["EXTNAME"]
            and dq.shape == (h["NAXIS2"], h["NAXIS1"])
        )
        a = dq[max(j - 2, 0) : j + 3, max(i - 2, 0) : i + 3]
        return dict(
            rec,
            name=name,
            key=k,
            center=int(dq[j, i]),
            flags=np.unique(a),
            nonzero=int(np.count_nonzero(a)),
            passes=bool(edge > 16 and not np.any(a)),
        )
    except Exception as e:
        return dict(rec, error=(type(e).__name__ + " " + str(e))[:140])


if __name__ == "__main__":
    names = {r["md5sum"]: r["archive_filename"] for r in read("window_train")["rows"]}
    for l in ["old", "recent", "validation", "late"]:
        names.update({r["md5sum"]: r["archive_filename"] for r in read("jobs_" + l)})
    names.update(
        {r["md5sum"]: r["archive_filename"] for r in load(R / "cohort.json")["jobs"]}
    )
    names.update(
        {r["md5sum"]: r["archive_filename"] for r in load(P / "results/noir.json")}
    )
    years = [2023, 2013, 2012, 2014, 2015, 2016, 2017, 2018, 2022, 2024, 2025]
    lookup = {}
    with Pool(4) as pool:
        for ls in pool.map(inventory, years):
            for row in ls:
                lookup[row["archive_filename"]] = row
    for stage in ["ctrl", "new", "prior"]:
        js = [(stage, r) for r in load(R / ("refs_" + stage + ".json"))]
        out = []
        for r in Pool(5).map(request, js):
            out.append(r)
            print(
                stage,
                len(out),
                r["expnum"],
                r.get("error", r.get("passes")),
                flush=True,
            )
            save("dq_" + stage, out)
        if stage == "ctrl":
            assert sum(v.get("passes", False) for v in out) >= 4
