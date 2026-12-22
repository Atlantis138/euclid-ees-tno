"""Frozen inputs from the earlier study. All new requests use a new workspace."""

import os, sys, json
from pathlib import Path

here = Path(__file__).resolve().parents[1]
config = json.loads((here / "config/frozen.json").read_text())
old = here.parent / config["prior"]
sys.path.insert(1, str(old / "code"))
cache = Path(os.environ["CACHE"])
os.environ["P1589_CACHE"] = str(cache)
from base import *

R = here / "results"


def read(name):
    return load(old / "results" / (name + ".json"))


def save(name, obj):
    dump(R / (name + ".json"), obj)


fetch("de440s.bsp", "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp")
from subextra import *
from collections import Counter, defaultdict
from functools import lru_cache

f0 = read("offsetfit")["fits"][config["fit"]]
p0 = np.asarray(f0["p"])
family17 = read("region17")
spline = CubicSpline([r["s"] for r in family17], [r["p"] for r in family17])
rivals = spline((np.array(config["rival_indices"]) - 860) * 0.004)


def coords(mjd, site=SUBARU, ps=None):
    fn = track(Time(np.atleast_1d(mjd), format="mjd"), site)
    return np.array([fn(p) for p in ([p0, *rivals] if ps is None else ps)])


def approx(start=49718, stop=61450, site=SUBARU):
    d = np.arange(start, stop, 3.0)
    z = predict([p0], Time(d, format="mjd"), site)[0]
    z[:, 0] = (z[:, 0] + 180) % 360 - 180
    return CubicSpline(d, z)


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (tuple, list)):
        return [clean(v) for v in o]
    if isinstance(o, (np.ndarray, np.generic)):
        return clean(o.tolist())
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o
