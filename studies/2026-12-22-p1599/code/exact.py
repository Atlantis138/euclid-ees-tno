"""Follow returned campaign dates to their own predicted fields using headers alone."""

from more import *


def hit(job):
    day, band, ssp = job
    p = load(O / "prediction.json")["noP5"][0]["p"]
    q = track(Time([day + 0.37], format="mjd"))(p)[0]
    k = "D%d" % day + band + ("SSP" if ssp else "LA")
    file = O / "extra" / k
    if file.exists():
        return load(file)
    z = warp((k, *q, 4, band, ssp))
    dump(file, z)
    return z


if __name__ == "__main__":
    system()
    tasks = {
        (58779, "Z", True),
        (58792, "Y", True),
        (57984, "R", True),
        (57992, "R", True),
    }
    for i in range(5):
        for path in (O / "extra").glob("*"):
            v = load(path)
            for r in v.get("rows", []):
                d = int(r["mjd"])
                if d not in (58758, 58788):
                    tasks.add((d, *v["job"][-2:]))
        with Pool(2) as pool:
            list(pool.map(hit, sorted(tasks)))
        if i < 4:
            time.sleep(35)
