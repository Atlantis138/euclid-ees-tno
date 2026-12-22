"""PS1 warp timing and F51 cutout selection."""

from common import *
from fit import *
from survey import files
from astropy.io import fits
from astropy.wcs import WCS
import warnings

warnings.filterwarnings("ignore")
F51 = site("F51")


def eris(tm, name):
    q = dict(
        format="json",
        COMMAND="'136199;'",
        CENTER="'F51'",
        EPHEM_TYPE="OBSERVER",
        QUANTITIES="'1,9,36'",
        CSV_FORMAT="YES",
        ANG_FORMAT="DEG",
        EXTRA_PREC="YES",
        TLIST=" ".join(f"{a+2400000.5:.9f}" for a in tm),
    )
    f = query(
        "ps/eris_" + name + ".json",
        "https://ssd.jpl.nasa.gov/api/horizons.api",
        params=q,
    )
    data = load(f)["result"].split("$$SOE")[1].split("$$EOE")[0]
    z = np.array(
        [
            [float(a.split(",")[k]) for k in [3, 4, 7, 8]]
            for a in data.strip().splitlines()
        ]
    )
    assert len(z) == len(tm) and np.max(z[:, 2:]) < 60
    return z


def control():
    ts = np.sort(
        np.concatenate(
            [
                v + np.arange(-30, 31, 10)
                for v in [56220.0, 56590.0, 56940.0, 55490.0, 55855.0]
            ]
        )
    )
    z = eris(ts, "coarse35")
    fn = CubicSpline(ts, z[:, :2])
    use = []
    for date in [56220.0, 56590.0, 56940.0, 55490.0, 55855.0]:
        for row in files(fn(date)):
            t = row["mjd"]
            if abs(t - date) > 20 or row["bad"] or row["band"] == "y":
                continue
            if np.linalg.norm(fn(t) - fn(date)) < 0.08:
                use.append(row)
        if len(use) >= 5:
            break
    use = sorted(use, key=lambda r: r["mjd"])[:10]
    print("control", len(use), flush=True)
    if not use:
        return []
    precise = eris([r["mjd"] for r in use], "exact")
    return [dict(r, sky=s[:2], unc=s[2:]) for r, s in zip(use, precise)]


def targets(second=False):
    oldrows = load(R / ("panstarrs_peak.json" if second else "panstarrs.json"))["rows"]
    visits = [r for r in oldrows if r["band"] != "y"]
    t = Time([r["mjd"] for r in visits], format="mjd")
    pred = predict(
        [read("fit_link")["p"] if not second else load(R / "peak.json")["p"]], t, F51
    )[0]
    return [dict(j, sky=q, second=second) for j, q in zip(visits, pred)]


def cut(r):
    x, y = r["sky"]
    key = ("ps_peak/" if r.get("second") else "ps/") + Path(r["file"]).name
    try:
        f = query(
            key,
            "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
            params=dict(
                ra=f"{x%360:.7f}",
                dec=f"{y:.7f}",
                size=240,
                format="fits",
                red=r["file"],
            ),
            timeout=65,
            attempts=3,
        )
        with fits.open(f) as hd:
            h = hd[0].header
            shape = hd[0].data.shape
            return dict(
                r,
                local=key,
                shape=shape,
                meta={
                    k: h[k]
                    for k in ["MJD-OBS", "MJD", "EXPTIME", "MAGZP", "FWHM", "FILTER"]
                    if k in h
                },
            )
    except Exception as e:
        return dict(r, error=str(e)[:130])


if __name__ == "__main__":
    tag = cmd[0]
    jobs = control() if tag == "control" else targets(tag == "peak")
    out = []
    for i, r in enumerate(Pool(4).map(cut, jobs)):
        print(i, r.get("error", r.get("meta")), flush=True)
        out.append(r)
        save("ps1_" + tag, out)
