"""R1 (zero-trust review of P1-574): is it an already catalogued distant object?
MPC Distant.txt (all TNOs/Centaurs, numbered and unnumbered, MPCORB format), two-body heliocentric propagation
to each epoch, geocentric astrometric RA/Dec with light time; flag anything within RADIUS. Earth from JPL Horizons.
Positions of P1-574 at each epoch: our own (2023 DECam) or Codex's claimed ones (to test identity, not truth)."""

import json, sys, urllib.request, urllib.parse
import numpy as np

MPC = "/tmp/Distant.txt"
OUT = "results/known.json"
RADIUS = 600.0  # arcsec; 2-body over <=22 yr can be off by arcminutes
K = 0.01720209895
EPS = np.radians(23.4392911)
EPOCHS = [
    ("2023-12-31T01:32:28", 12.832269, 5.751504, "P5"),
    ("2023-12-31T01:32:28", 12.737117, 5.898348, "control field"),
]


def unpack_epoch(s):
    c = {"I": 1800, "J": 1900, "K": 2000}[s[0]] + int(s[1:3])
    m = int(s[3], 36)
    d = int(s[4], 36)
    from astropy.time import Time

    return Time(f"{c}-{m:02d}-{d:02d}", scale="tt").jd


def horizons_earth(utc):
    from astropy.time import Time

    jd = Time(utc, scale="utc").tdb.jd
    q = dict(
        format="json",
        COMMAND="'399'",
        CENTER="'500@10'",
        EPHEM_TYPE="VECTORS",
        REF_PLANE="ECLIPTIC",
        OUT_UNITS="AU-D",
        VEC_TABLE="2",
        TLIST=f"'{jd}'",
        CSV_FORMAT="YES",
    )
    r = hz(q)
    row = r["result"].split("$$SOE")[1].split("$$EOE")[0].strip().split(",")
    return jd, np.array([float(x) for x in row[2:5]])


def hz(q):
    import time

    for k in range(6):
        try:
            return json.load(
                urllib.request.urlopen(
                    "https://ssd.jpl.nasa.gov/api/horizons.api?"
                    + urllib.parse.urlencode(q),
                    timeout=120,
                )
            )
        except Exception as ex:  # noqa: BLE001
            print("horizons retry", k, ex)
            time.sleep(3 * (k + 1))
    raise RuntimeError("horizons")


def kepler_E(M, e):
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def helio(el, jd):
    a, e, i, O, w, M0, n, ep = el.T
    M = np.radians(M0) + np.radians(n) * (jd - ep)
    E = kepler_E(np.mod(M, 2 * np.pi), e)
    x = a * (np.cos(E) - e)
    y = a * np.sqrt(1 - e * e) * np.sin(E)
    i, O, w = np.radians(i), np.radians(O), np.radians(w)
    cO, sO, cw, sw, ci, si = (
        np.cos(O),
        np.sin(O),
        np.cos(w),
        np.sin(w),
        np.cos(i),
        np.sin(i),
    )
    X = (cO * cw - sO * sw * ci) * x + (-cO * sw - sO * cw * ci) * y
    Y = (sO * cw + cO * sw * ci) * x + (-sO * sw + cO * cw * ci) * y
    Z = (sw * si) * x + (cw * si) * y
    return np.array([X, Y, Z]).T


rows, names = [], []
for ln in open(MPC):
    if len(ln) < 160 or not ln[20:25].strip():
        continue
    try:
        rows.append(
            [
                float(ln[92:103]),
                float(ln[70:79]),
                float(ln[59:68]),
                float(ln[48:57]),
                float(ln[37:46]),
                float(ln[26:35]),
                float(ln[80:91]),
                unpack_epoch(ln[20:25]),
            ]
        )
        names.append(ln[166:194].strip() or ln[0:7].strip())
    except ValueError:
        pass
el = np.array(rows)
el = el[:, [0, 1, 2, 3, 4, 5, 6, 7]]
print(len(el), "orbits")
out = []
for utc, ra, dec, src in EPOCHS:
    if ra is None:
        r = json.load(
            open("/home/user/my-pages/euclid-ees/pipeline/work/dq2/res_P1-574.json")
        )["peak"]
        ra, dec = r["ra"], r["dec"]
    jd, E = horizons_earth(utc)
    P = helio(el, jd)
    for _ in range(2):
        d = np.linalg.norm(P - E, axis=1)
        P = helio(el, jd - d * 0.0057755183)
    g = P - E
    # ecliptic -> equatorial
    x, y, z = (
        g[:, 0],
        g[:, 1] * np.cos(EPS) - g[:, 2] * np.sin(EPS),
        g[:, 1] * np.sin(EPS) + g[:, 2] * np.cos(EPS),
    )
    r_ = np.degrees(np.arctan2(y, x)) % 360
    d_ = np.degrees(np.arcsin(z / np.sqrt(x * x + y * y + z * z)))
    sep = (
        np.degrees(
            np.arccos(
                np.clip(
                    np.sin(np.radians(d_)) * np.sin(np.radians(dec))
                    + np.cos(np.radians(d_))
                    * np.cos(np.radians(dec))
                    * np.cos(np.radians(r_ - ra)),
                    -1,
                    1,
                )
            )
        )
        * 3600
    )
    k = np.argsort(sep)[:5]
    near = [
        dict(
            name=names[j],
            sep_arcsec=round(float(sep[j]), 1),
            a=float(el[j, 0]),
            dist_au=round(float(np.linalg.norm(g[j])), 2),
        )
        for j in k
    ]
    print(utc, src, "nearest:", [(n["name"], n["sep_arcsec"]) for n in near[:3]])
    out.append(
        dict(
            utc=utc,
            source=src,
            ra=ra,
            dec=dec,
            within_radius=[n for n in near if n["sep_arcsec"] < RADIUS],
            nearest=near,
        )
    )
json.dump(
    dict(
        n_orbits=len(el), radius_arcsec=RADIUS, mpc_file="MPC Distant.txt", epochs=out
    ),
    open(OUT, "w"),
    indent=1,
)
