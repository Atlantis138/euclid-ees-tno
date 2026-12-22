from hs import *
from astropy.coordinates import SkyCoord
from astropy import units as u


def pos(v):
    return SkyCoord(v["ra_bore"], v["dec_bore"], unit=(u.hourangle, u.deg)).to_string(
        "decimal", precision=7
    )


def ephem(name):
    vs = [v for v in visits() if v["date_obs"][-2:] != "14"]
    ts = np.array([v["mjd"] + 75 / 86400 for v in vs])
    q = dict(
        format="json",
        COMMAND="'" + name + ";'",
        CENTER="'T09'",
        EPHEM_TYPE="OBSERVER",
        QUANTITIES="'1,9,36'",
        CSV_FORMAT="YES",
        ANG_FORMAT="DEG",
        EXTRA_PREC="YES",
        TLIST=" ".join(f"{d+2400000.5:.9f}" for d in ts),
    )
    f = fetch(
        "hor/" + name + ".json", "https://ssd.jpl.nasa.gov/api/horizons.api", params=q
    )
    txt = load(f)["result"]
    if "$$SOE" not in txt:
        print(txt[:500])
        return
    rows = [
        l.split(",")
        for l in txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    ]
    print(name, rows[0])
    coord = np.array([[float(r[3]), float(r[4])] for r in rows])
    dump(O / (name + ".json"), dict(sky=coord, mjd=ts))
    for day in [15, 16, 17]:
        v = anchors(True, day)[0]
        center = (
            coord[vs.index(v)]
            - np.fromstring(pos(v), sep=" ")
            + np.fromstring(pos(vs[0]), sep=" ")
        )
        d = sorted(
            [
                (
                    np.linalg.norm((center - r["center"]) * [1, 2]),
                    r["ccd"],
                    (center - r["center"]).round(4),
                )
                for r in load(O / "layout.json")
            ]
        )
        print(name, day, center, d[:2])


if __name__ == "__main__":
    list(Pool(3).map(ephem, ["308933", "594994", "2015 RJ278"]))
