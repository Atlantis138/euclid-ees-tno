"""Probe previous HSC campaigns with real warps, recording epoch and WCS availability."""

from predict import *
from astropy.io import fits
from astropy.wcs import WCS
import tarfile, io, warnings

warnings.filterwarnings("ignore")


def warp(job):
    name, ra, de, half, band, ssp = job
    auth = "HSCSSP" if ssp else "HSCLA"
    url = (
        "https://"
        + (
            "hsc-release.mtk.nao.ac.jp/das_cutout/pdr3"
            if ssp
            else "hscla.mtk.nao.ac.jp/das_cutout/la2020"
        )
        + "/cgi-bin/cutout"
    )
    params = dict(
        ra=f"{ra:.7f}deg",
        dec=f"{de:.7f}deg",
        sw=f"{half}arcsec",
        sh=f"{half}arcsec",
        type="warp",
        filter="HSC-" + band,
        rerun="pdr3_wide" if ssp else "la2020",
        image="true",
        mask="true",
        variance="true",
    )
    rows = []
    try:
        f = fetch(
            "warp/" + name + ".tar",
            url,
            params=params,
            auth=auth,
            timeout=420,
            attempts=3,
        )
        with tarfile.open(f) as tar:
            for m in tar:
                if not m.name.endswith(".fits"):
                    continue
                data = tar.extractfile(m).read()
                with fits.open(io.BytesIO(data)) as hd:
                    h = hd[0].header
                    rows.append(
                        dict(
                            id=m.name,
                            mjd=Time(h["DATE-AVG"], scale="tai").utc.mjd,
                            exp=h.get("EXPTIME"),
                            filter=h.get("FILTER"),
                            corners=WCS(hd[1].header).calc_footprint(),
                            sha256=hashlib.sha256(data).hexdigest(),
                        )
                    )
        print(name, len(rows), sorted(set(int(r["mjd"]) for r in rows)), flush=True)
        return dict(name=name, job=job, rows=rows)
    except Exception as e:
        print(name, repr(e)[:110], flush=True)
        return dict(name=name, job=job, error=str(e)[:140])


if __name__ == "__main__":
    z = load(O / "fit_link.json")
    jobs = []
    for date in [
        "2019-10-02",
        "2019-11-01",
        "2018-10-10",
        "2017-09-23",
        "2016-10-05",
        "2021-10-07",
        "2022-10-01",
    ]:
        t = Time([date + "T11:00"])
        q, S = ellipse(z, track(t))
        print(date, q, np.sqrt(np.linalg.eigvalsh(S[0])), flush=True)
        if date == "2019-10-02":
            jobs.append((date + "R", *q[0], 70, "R", False))
        if date < "2020":
            for b in ["R", "G", "I", "Z"]:
                jobs.append((date + b + "ssp", *q[0], 9, b, True))
            if date != "2019-10-02":
                jobs.append((date + "R", *q[0], 9, "R", False))
    out = []
    for r in Pool(3).map(warp, jobs):
        out.append(r)
        dump(O / "hsc_other.json", out)
