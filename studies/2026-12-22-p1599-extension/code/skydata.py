"""Cache cutouts and reference-star data without displaying or judging science pixels."""

from shared import *


def prior_info():
    seen = set()
    for tag in ["old", "recent", "validation", "late"]:
        for row in read("jobs_" + tag):
            if not row.get("files"):
                continue
            n = row["md5sum"]
            a = load(cache / "decam" / (n + ".json"))[0]
            mid = Time(a["DATE-OBS"]).mjd + a["EXPTIME"] / 172800
            pred = coords(mid, W84)[:, 0]
            exp = a["EXPNUM"]
            if exp in seen:
                continue
            for path in row["files"]:
                h = fits.getheader(cache / path, 1)
                w = WCS(h).celestial
                x, y = w.all_world2pix(*pred[0], 0)
                margin = min(x, y, h["NAXIS1"] - 1 - x, h["NAXIS2"] - 1 - y)
                if margin >= 12:
                    seen.add(exp)
                    yield dict(
                        id=n,
                        expnum=exp,
                        source=tag,
                        mid=mid,
                        pred=pred,
                        band=row["ifilter"][0],
                        margin=float(margin),
                        f=path,
                    )
                    break


def control():
    info = read("p5")["P1-570"]
    a = info["original"]
    ra, de = a["ra"], a["dec"]
    for r in info["frames"]:
        c = np.array([ra, de]) + np.array(info["velocity"]) * (r["jd"] - tref) * 24 / [
            3580,
            3600,
        ]
        key = r["id"]
        path = f"decam/{key}-{r['hdu']}.fits"
        yield dict(
            id=key,
            expnum=fits.getheader(cache / path)["EXPNUM"],
            source="SE106",
            mid=r["jd"] - 2400000.5,
            pred=[c],
            band=r["band"],
            f=path,
        )


def new():
    for r in load(R / "decam_files.json"):
        if "error" not in r:
            yield dict(
                id=r["md5sum"],
                expnum=r["expnum"],
                source="new",
                mid=r["tm"],
                pred=r["pred"],
                band=r["ifilter"][0].lower(),
                f=r["f"],
            )


def template(r):
    key = "reference/" + r["id"] + ".fits"
    x, y = r["pred"][0]
    b = r["band"]
    if b == "y":
        b = "z"
    try:
        f = fetch(
            key,
            "https://www.legacysurvey.org/viewer/fits-cutout",
            params=dict(
                ra=f"{x:.7f}",
                dec=f"{y:.7f}",
                layer="ls-dr10",
                pixscale=0.262,
                bands=b,
                size=384,
            ),
            timeout=80,
            attempts=3,
        )
        fits.getheader(f)
        return dict(r, ref=key)
    except Exception as e:
        return dict(r, referror=str(e)[:130])


def gaia(name):
    cond = {
        "control": "ra BETWEEN 12 AND 13.4 AND dec BETWEEN 4.9 AND 6.2",
        "recent": "ra BETWEEN 8 AND 17 AND dec BETWEEN 3 AND 8",
        "old": "(ra BETWEEN 0 AND 10 OR ra BETWEEN 356 AND 360) AND dec BETWEEN -2 AND 5",
    }
    q = (
        "SELECT ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE "
        + cond[name]
        + " AND ruwe<1.4 AND phot_g_mean_mag BETWEEN 16 AND 20 AND pmra IS NOT NULL AND bp_rp BETWEEN 0.5 AND 1.6"
    )
    try:
        f = fetch(
            "gaia/" + name + ".csv",
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=120,
            attempts=3,
        )
        print(name, f.stat().st_size, f.read_text()[:50], flush=True)
    except Exception as e:
        print(name, str(e)[:80], flush=True)


if __name__ == "__main__":
    if "gaia" in cmd:
        list(Pool(2).map(gaia, ["control", "old", "recent"]))
    else:
        label = cmd[0]
        jobs = list(dict(ctrl=control, prior=prior_info, new=new)[label]())
        print(label, len(jobs), flush=True)
        save("inputs_" + label, jobs)
        out = []
        for r in Pool(4).map(template, jobs):
            print(len(out), r["expnum"], r.get("referror", "ok"), flush=True)
            out.append(r)
            save("refs_" + label, out)
