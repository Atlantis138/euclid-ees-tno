"""Build the sky track from adopted orbit B and the original measured directions.

Run from repository root with a local DE440s kernel and a scratch directory.
This is a rendering step, not a refit. No archived scripts are run in place.
"""
import csv
import json
import shutil
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.coordinates import EarthLocation, solar_system_ephemeris
from astropy.time import Time
from astropy.utils import iers


def engine(work, kernel):
    work.mkdir(exist_ok=True, parents=True)
    src = Path("archive/euclid-ees/subaru")
    for rel in ["code/orbit.py", "validation/code/frozen.py"]:
        dst = work / rel
        dst.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(src / rel, dst)
    sys.path.insert(0, str((work / "validation/code").resolve()))
    import frozen
    assert frozen.digest(kernel) == frozen.KERNEL_SHA
    iers.conf.auto_download = False
    solar_system_ephemeris.set(str(kernel.resolve()))
    frozen.SITES["earth"] = EarthLocation.from_geocentric(0, 0, 0, unit="m")
    orbit = json.loads(Path("orbits/p1574.json").read_text())

    def predict(times, site):
        return frozen.project(orbit, kernel, Time(times), site, False)[0]

    return orbit, predict


def main(work, kernel):
    orbit, predict = engine(work, kernel)
    with open("brief/supplement/astrometry.csv") as f:
        rows = list(csv.DictReader(f))
    pts = []
    for r in rows:
        day = r["utc"][:10]
        if day[:4] == "2023":
            key = ("Euclid" if "Euclid" in r["observatory"] else "DECam") + "-2023"
        else:
            key = day
        if key in orbit["groups"]:
            pts.append([r["utc"], float(r["ra_deg"]), float(r["dec_deg"]), key])
    assert Counter(p[3] for p in pts) == Counter(orbit["groups"])
    times = Time(np.arange(Time(pts[0][0]).mjd, Time(pts[-1][0]).mjd, 3), format="mjd")
    times = Time(np.r_[times.mjd, Time(pts[-1][0]).mjd], format="mjd")
    path = predict(times, "earth")
    for key, site in [("2016", "decam"), ("2018", "decam"), ("2019", "subaru"), ("2020", "subaru"), ("DECam", "decam")]:
        subset = [p for p in pts if p[3].startswith(key)]
        xy = predict([p[0] for p in subset], site)
        error = np.max(np.linalg.norm(xy - [p[1:3] for p in subset], axis=1))*3600
        print(key, "max sky offset (arcsec)", round(error, 3))
        assert error < 1
    out = dict(solution=orbit["solution"], measured=pts, geocentric=path.round(6).tolist())
    Path("site/data/p1574_sky.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
