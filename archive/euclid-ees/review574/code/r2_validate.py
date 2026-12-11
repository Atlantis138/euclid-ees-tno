"""Validate r2_orbit's forward model on a known TNO: take 2013 SE106's barycentric state from Horizons at t0,
predict astrometric RA/Dec at the P1-574 observation times/sites, compare with Horizons' own astrometric RA/Dec."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r2_orbit as R

obs = json.load(open(os.path.join(R.RES, "r2_obs.json")))
t0 = float(np.mean([o["tdb"] for o in obs if o["epoch"] == "2023"]))
st = R.vectors("DES=2013 SE106;", "500@0", [t0])[0]
ra, dec, d = R.predict(st, t0, obs)
SITEC = {"euclid": "500@-680", "decam": "W84", "decam2023": "W84", "subaru": "568", "cfht": "568"}
worst = 0
for o, a, b in zip(obs, ra, dec):
    from astropy.time import Time
    q = dict(format="json", COMMAND="'DES=2013 SE106;'", CENTER=f"'{SITEC[o['site']]}'", MAKE_EPHEM="YES", EPHEM_TYPE="OBSERVER",
             TLIST=f"'{o['tdb']:.9f}'", TIME_TYPE="TT", QUANTITIES="'1'", CSV_FORMAT="YES", ANG_FORMAT="DEG", EXTRA_PREC="YES")
    r = R.hz(q)["result"]
    row = r.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")
    hra, hde = float(row[3]), float(row[4])
    e = ((a - hra + 180) % 360 - 180) * np.cos(np.radians(hde)) * 3600; n = (b - hde) * 3600
    worst = max(worst, np.hypot(e, n))
    print(f"{o['epoch']:>10} {o['site']:9} model-Horizons E {e:8.3f}\" N {n:8.3f}\"")
R.save_cache()
print("worst", worst)
