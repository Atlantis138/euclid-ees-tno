"""MPCORB coarse screen. Kepler routine from P1-583 known.py, 5a21b2c."""

from family import *

MPC = W / "Distant.txt"
EPS = np.deg2rad(23.4392911)


def unpack_epoch(s):
    c = {"I": 1800, "J": 1900, "K": 2000}[s[0]] + int(s[1:3])
    m = int(s[3], 36)
    d = int(s[4], 36)
    from astropy.time import Time

    return Time(f"{c}-{m:02d}-{d:02d}", scale="tt").jd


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


def coords(t, site):
    E = topocenter(t, site) - get_body_barycentric("sun", t).xyz.to_value(u.au)
    P = helio(el, t.tdb.jd)
    R = np.array(
        [[1, 0, 0], [0, np.cos(EPS), np.sin(EPS)], [0, -np.sin(EPS), np.cos(EPS)]]
    )
    for _ in range(3):
        d = np.linalg.norm(P @ R - E, axis=1)
        P = helio(el, t.tdb.jd - d / C)
    return sky(P @ R - E)


if __name__ == "__main__":
    out = {}
    for label, t, site, cen, radius in [
        ("control", Time(tref, format="jd"), W84, [12.71078, 5.50870], 0.17),
        ("P5", Time(tref, format="jd"), W84, [p5["ra"], p5["dec"]], 0.17),
        ("Oct", Time("2019-10-02T09:00:00"), SUBARU, [8.56, 3.78], 1.2),
        ("Nov", Time("2019-11-01T09:00:00"), SUBARU, [8.02, 3.53], 1.5),
    ]:
        pr = coords(t, site)
        vel = (coords(t + 0.5 * u.hour, site) - coords(t - 0.5 * u.hour, site)) * [
            3580,
            3600,
        ]
        sep = np.linalg.norm((pr - cen) * [0.994, 1], axis=1)
        out[label] = [
            dict(name=names[i], sky=pr[i], speed=vel[i], sep=sep[i] * 3600)
            for i in np.argsort(sep)
            if sep[i] < radius or i == np.argmin(sep)
        ]
        print(label, out[label][:15])
    dump(O / "distant.json", dict(count=len(names), epochs=out))
