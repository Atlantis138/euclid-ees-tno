from hsc import *
from refit import t0
from maps import mad, gaussian_filter, map_coordinates, WCS

fit = json.load(open("results/joint.json"))[:2]
days = ["2019-12-02", "2018-11-02"]
pr = propagate(np.array([r["state"] for r in fit]), t0, Time(days) + 0.36 * u.day)
jobs = [
    (str(j) + "x" + days[k], *pr[j, k], f, 40, True)
    for j in range(2)
    for k, f in enumerate("IG")
]


def compare(row):
    name, x, y, f, *_ = row
    path = Path("/tmp/hsc583") / (name + f)
    if not list(path.glob("*.fits")):
        get(row)
    files = sorted(path.glob("*.fits"))
    if not files:
        return []
    tt = Time([fits.getheader(p)["DATE-AVG"] for p in files], scale="tai")
    xy = propagate(np.array([fit[int(name[0])]["state"]]), t0, tt)[0]
    out = []
    for t, p, (ra, de) in zip(tt, files, xy):
        if t.utc.isot[:10] != name[2:]:
            continue
        h = fits.open(p)
        a = h[1].data.astype(float)
        x, y = WCS(h[1].header).all_world2pix(ra, de, 0)
        a -= np.nanmedian(a)
        b = gaussian_filter(np.nan_to_num(a), 2.2)
        b[~np.isfinite(a)] = np.nan
        z = (b - np.nanmedian(b)) / mad(b)
        s = map_coordinates(z, [[y], [x]], order=1, cval=np.nan)[0]
        out.append(
            [name, p.stem, t.utc.isot, ra, de, float(s) if np.isfinite(s) else None]
        )
    return out


out = list(cf.ThreadPoolExecutor(3).map(compare, jobs))
json.dump(out, open("results/testssp.json", "w"))
