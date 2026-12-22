from hscla_list import *
from hs import *
from astropy.coordinates import SkyCoord
from astropy import units as u
from fit import track


def get(job):
    v, cc = job
    c = "050" if "050" in cc else cc[0]
    r = dict(dir="02831", visit=int(v))
    try:
        f = fetch("bore/" + v, url(r, c), (0, 20160), "HSCLA")
        h = fits.Header.fromstring(f.read_bytes().decode("ascii", errors="replace"))
        q = SkyCoord(h["RA2000"], h["DEC2000"], unit=(u.hourangle, u.deg))
        return dict(
            r,
            ccd=c,
            center=[q.ra.deg, q.dec.deg],
            time=Time(h["DATE-AVG"], scale="tai").utc.mjd,
            exptime=h["EXPTIME"],
        )
    except Exception as e:
        print(str(e)[:160], flush=True)


if __name__ == "__main__":
    data = listing("02831")
    rows = [r for r in Pool(5).map(get, data.items()) if r]
    tt = Time([r["time"] for r in rows], format="mjd")
    fn = track(tt)
    prof = load(O / "profile.json")
    coords = np.array([fn(r["p"]) for r in prof])
    for i, r in enumerate(rows):
        r["min_deg"] = np.min(
            np.linalg.norm((coords[:, i] - r["center"]) * [0.994, 1], axis=1)
        )
    dump(
        O / "bores.json",
        dict(
            total=len(data),
            valid=len(rows),
            min_sep=min(r["min_deg"] for r in rows),
            rows=rows,
        ),
    )
    print(len(rows), sorted(rows, key=lambda r: r["min_deg"])[:2])
