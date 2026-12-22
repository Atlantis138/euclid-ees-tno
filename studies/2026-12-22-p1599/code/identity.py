"""Pointing checks based on actual HSC positions. No astrometric submission."""

from fit import *
from astropy.coordinates import SkyCoord


def query(job):
    label, r, engine = job
    site = "W84" if label == "P5" else "T09"
    t = Time(r["mjd"], format="mjd")
    x, y = r["psf"]["radec"]
    try:
        if engine == "sky":
            q = {
                "-ep": t.jd,
                "-ra": x,
                "-dec": y,
                "-rd": 0.18,
                "-mime": "text",
                "-loc": site,
                "-output": "all",
                "-filter": "0",
            }
            f = fetch(
                "id/" + label + ".txt",
                "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
                params=q,
            )
            resp = f.read_text()
        else:
            c = SkyCoord(x, y, unit="deg")
            q = {
                "mpc-code": site,
                "obs-time": t.isot.split(".")[0],
                "fov-ra-center": str(
                    c.ra.to_string(unit="hourangle", sep="-", precision=2, pad=True)
                ),
                "fov-dec-center": str(
                    c.dec.to_string(unit="deg", sep="-", precision=1, pad=True)
                ),
                "fov-ra-hwidth": 0.08,
                "fov-dec-hwidth": 0.08,
                "two-pass": "true",
                "suppress-first-pass": "true",
                "mag-required": "false",
                "req-elem": "false",
                "vmag-lim": 27,
                "sb-kind": "a",
            }
            f = fetch(
                "id/" + label + ".json",
                "https://ssd-api.jpl.nasa.gov/sb_ident.api",
                params=q,
                timeout=120,
            )
            resp = load(f)
        print(label, engine, str(resp)[:170], flush=True)
        return dict(engine=engine, epoch=label, response=resp)
    except Exception as e:
        return dict(engine=engine, epoch=label, error=str(e)[:100])


def accurate(name):
    tm = tref + np.array([-1, 0, 1]) / 24
    q = dict(
        COMMAND="'" + name + ";'",
        CENTER="'W84'",
        EPHEM_TYPE="OBSERVER",
        QUANTITIES="'1,9,36'",
        CSV_FORMAT="YES",
        ANG_FORMAT="DEG",
        EXTRA_PREC="YES",
        TLIST=" ".join(f"{d:.9f}" for d in tm),
    )
    try:
        rows = horizons(q, W, "id" + name)
        a = np.array([[float(r[i]) for i in [3, 4, 7, 8]] for r in rows])
        return dict(
            name=name,
            rows=rows,
            speed=residual(a[2:, :2], a[:1, :2])[0] / 2,
            offset=residual(a[1:2, :2], np.array([[p5["ra"], p5["dec"]]]))[0],
            unc=a[1, 2:],
        )
    except Exception as e:
        return dict(name=name, error=str(e))


if __name__ == "__main__":
    jobs = [
        ("P5", dict(mjd=tref - 2400000.5, psf=dict(radec=[p5["ra"], p5["dec"]])), e)
        for e in ["sky", "jpl"]
    ]
    c = load(O / "2013 SE106.json")
    jobs.insert(
        0, ("control", dict(mjd=c["mjd"][8], psf=dict(radec=c["sky"][8])), "sky")
    )
    with Pool(3) as pool:
        h = list(pool.map(accurate, ["2013 SE106", "2015 RN280"]))
        print(h, flush=True)
        dump(O / "identity.json", dict(horizons=h, cone=list(pool.map(query, jobs))))
