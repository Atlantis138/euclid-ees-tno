from subextra import *
from astropy.time import Time
import csv


def ephem(name="2013 SE106"):
    tm = np.concatenate([d + np.arange(0.16, 0.57, 0.02) for d in [58758, 58788]])
    query = dict(
        format="json",
        COMMAND="'" + name + ";'",
        CENTER="'T09'",
        EPHEM_TYPE="OBSERVER",
        QUANTITIES="'1,9,36'",
        CSV_FORMAT="YES",
        ANG_FORMAT="DEG",
        EXTRA_PREC="YES",
        TLIST=" ".join(f"{d+2400000.5:.9f}" for d in tm),
    )
    f = fetch(
        "hor/" + name + ".json",
        "https://ssd.jpl.nasa.gov/api/horizons.api",
        params=query,
    )
    q = load(f)["result"].split("$$SOE")[1].split("$$EOE")[0]
    rows = [s.split(",") for s in q.strip().splitlines()]
    print(rows[0], flush=True)
    coords = np.array([[float(r[i]) for i in [3, 4, 7, 8]] for r in rows])
    assert len(rows) == len(tm) and np.max(coords[:, 2:]) < 60
    z = dict(mjd=tm, sky=coords[:, :2], unc=coords[:, 2:])
    dump(O / (name + ".json"), z)
    return z


def positions():
    states = load(O / "hsc.json")["conditional"]
    rows = []
    for day in [58758, 58788]:
        tm = Time([day + 0.25, day + 0.37, day + 0.49], format="mjd")
        fn = track(tm)
        for q in states:
            p = np.array(q["p"])
            sky = fn(p)
            rows.append(
                dict(
                    day=day,
                    rv=p[5],
                    state=p,
                    pos=sky[1],
                    vel=(sky[2] - sky[0]) * [3591, 3600] / 5.76,
                )
            )
    dump(O / "centers.json", rows)
    return rows


if __name__ == "__main__":
    rows = positions()
    z = ephem()
    tasks = []
    for d, b, ssp in [(58758, "R", False), (58788, "G", True)]:
        coord = CubicSpline(z["mjd"], z["sky"])(d + 0.37)
        tasks.append(("SE" + b, *coord, 23, b, ssp))
        for r in rows:
            if r["day"] == d and r["rv"] % 2 == 0:
                print(d, r["rv"], r["pos"], r["vel"], flush=True)
                tasks.append((b + "%+d" % r["rv"], *r["pos"], 4, b, ssp))
    out = []
    for r in Pool(3).map(warp, tasks):
        out.append(r)
        dump(O / "probes.json", out)
