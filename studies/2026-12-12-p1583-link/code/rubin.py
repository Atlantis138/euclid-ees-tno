from eph import *
import sqlite3
from matplotlib.path import Path as MPath


def polygon(s_region):
    toks = s_region.replace("POLYGON", " ").replace("ICRS", " ").split()
    xy = np.array(
        [
            float(x)
            for x in toks
            if x.replace(".", "", 1).replace("-", "", 1).replace("e", "", 1).isdigit()
        ]
    )
    return xy.reshape(-1, 2)


def inside(poly, ra, dec):
    """Point-in-polygon on the tangent plane at (ra, dec); returns (inside, distance to edge in arcsec)."""
    dra = ((poly[:, 0] - ra + 180) % 360 - 180) * np.cos(np.deg2rad(dec))
    p = np.c_[dra, poly[:, 1] - dec] * 3600
    path = MPath(np.vstack([p, p[:1]]))
    ins = bool(path.contains_point((0.0, 0.0)))
    a_, b_ = p, np.roll(p, -1, axis=0)
    ab = b_ - a_
    tt = np.clip(np.einsum("ij,ij->i", -a_, ab) / np.einsum("ij,ij->i", ab, ab), 0, 1)
    d = np.min(np.hypot(*(a_ + ab * tt[:, None]).T))
    return ins, float(d)


T = load()
out = []
for db in Path("/tmp").glob("*visits.db"):
    c = sqlite3.connect(db)
    m = c.execute(
        "select observationId,day_obs,band,fieldRA,fieldDec,exp_midpt_mjd,visitExposureTime,fiveSigmaDepth,s_region from observations where fieldRA between 8 and 26 and fieldDec between 0 and 16"
    ).fetchall()
    for row in m:
        if not row[-1] or row[5] is None:
            continue
        q = T(row[5])[:72]
        if np.min(np.linalg.norm(q - row[3:5], axis=1)) > 2.3:
            continue
        poly = polygon(row[-1])
        ix = [i for i, (a, b) in enumerate(q) if inside(poly, a, b)[0]]
        if ix:
            out.append([db.name, *row[:-1], ix])
    print(db, len(m), len(out))
json.dump(out, open("results/rubin.json", "w"))
