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


if __name__ == "__main__":
    rows = load(O / "hold.json") + load(O / "training.json")
    jobs = (
        [("control", load(O / "control_vet.json")[0], "sky")]
        + [(str(14 + i), r, "sky") for i, r in enumerate(rows)]
        + [
            (
                "P5",
                dict(mjd=tref - 2400000.5, psf=dict(radec=[p5["ra"], p5["dec"]])),
                "sky",
            ),
            ("16", rows[2], "jpl"),
        ]
    )
    out = []
    for r in Pool(2).map(query, jobs):
        out.append(r)
        dump(O / "identity.json", out)
