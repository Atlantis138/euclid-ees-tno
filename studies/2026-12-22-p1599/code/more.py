"""Additional header probes at the conditional ephemeris, rejecting wrong-date warps."""

from predict import *


def point(job):
    yr, month, band, ssp = job
    d = Time("%04d-%02d-15T09:00:00" % (yr, month))
    p = load(O / "prediction.json")["noP5"][0]["p"]
    q = track(Time([d.mjd], format="mjd"))(p)[0]
    k = "H%04d%02d" % (yr, month) + band + ("SSP" if ssp else "LA")
    path = O / "extra" / k
    path.parent.mkdir(exist_ok=True)
    z = warp((k, *q, 3, band, ssp))
    if z.get("rows"):
        for r in z["rows"]:
            pos = track(Time([r["mjd"]], format="mjd"))(p)[0]
            r["from_probe_arcsec"] = np.linalg.norm((q - pos) * [3590, 3600])
    dump(path, z)
    return z


if __name__ == "__main__":
    system()
    tasks = [
        (yr, 10, b, True)
        for yr in [2019, 2018, 2017, 2016, 2015, 2014]
        for b in "RIZGY"
    ]
    tasks += [
        (yr, 10, b, False)
        for yr in [2020, 2019, 2018, 2017, 2016, 2015, 2014]
        for b in "RIGZ"
    ]
    tasks += [(2019, 11, b, False) for b in "RIGZ"]
    with Pool(2) as pool:
        list(pool.map(point, tasks))
