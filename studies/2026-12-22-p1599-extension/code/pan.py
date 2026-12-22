"""PS1 DR2 single-warp inventory based on the P1-589 survey."""

from shared import *

F51 = EarthLocation.from_geodetic(-156.257, 20.707, 3055)


def files(pos):
    x, y = pos
    p = dict(ra=f"{x%360:.6f}", dec=f"{y:.6f}", filters="grizy", type="warp")
    try:
        f = fetch(
            "ps1/" + p["ra"] + "_" + p["dec"],
            "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
            params=p,
            timeout=40,
            attempts=3,
        )
        rows = [s.split() for s in f.read_text().splitlines()[1:]]
        return [
            dict(mjd=float(s[5]), band=s[4], file=s[7], bad=int(s[9]), query=[x, y])
            for s in rows
            if len(s) >= 10
        ]
    except Exception as e:
        print("failed", x, y, str(e)[:80], flush=True)
        return []


if __name__ == "__main__":
    T = approx(54900, 57600, F51)
    js = []
    for day in np.arange(55000, 57500, 2):
        xy = T(day)
        if js and np.linalg.norm(xy - js, axis=1).min() < 0.13:
            continue
        js.append(xy)
    print(len(js), flush=True)
    xy = {}
    for ls in Pool(4).map(files, js):
        for r in ls:
            t = r["mjd"]
            if not 55000 <= t <= 57500 or r["bad"]:
                continue
            if np.linalg.norm(T(t) - r["query"]) < 0.32:
                xy[tuple(T(t).round(3))] = T(t)
    print("exact", len(xy), flush=True)
    out = {}
    for ls in Pool(4).map(files, xy.values()):
        for r in ls:
            if r["bad"] or np.linalg.norm(T(r["mjd"]) - r["query"]) > 0.0015:
                continue
            key = r["file"].split(".")[-2]
            c = coords(r["mjd"], F51)[:, 0]
            out[key] = dict(r, sky=c[0], alt=c[1:])
    print(len(out), Counter(r["band"] for r in out.values()))
    save(
        "pan",
        dict(
            probes=js,
            exact=list(xy.values()),
            jobs=sorted(out.values(), key=lambda r: r["mjd"]),
        ),
    )
