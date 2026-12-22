"""Second ITF screen independent of the coarse rate cut. All dates in the configured window."""

from fit import *
from itf import parse
from associate import context
from scipy.spatial import cKDTree
import gzip, collections

data = load(O / "profile.json")
grid = np.array([r["s"] for r in data])
ps = np.array([r["p"] for r in data])
nodes = np.arange(49710, 61415, 4)
T = predict(ps, Time(nodes, format="mjd")).transpose(1, 0, 2)
T[:, :, 0] = (T[:, :, 0] + 180) % 360 - 180
np.save(W / "itftrack", T)
F = CubicSpline(nodes, T)
days = np.arange(49710, 61410)
sky = F(days + 0.5)
lo, hi = sky.min(1) - 0.35, sky.max(1) + 0.35
counts = collections.Counter()
bins = collections.defaultdict(list)
for line in gzip.open(W / "itf.txt.gz", "rt", errors="ignore"):
    if line[14] in "srv":
        continue
    try:
        d, x, y = parse(line)
    except (ValueError, KeyError, IndexError):
        continue
    j = int(d) - 49710
    if j < 0 or j >= len(days):
        continue
    counts["parsed"] += 1
    if lo[j, 0] < x < hi[j, 0] and lo[j, 1] < y < hi[j, 1]:
        bins[int(d)].append([d, x, y, line.rstrip()])
print(len(bins), flush=True)
groups_itf = collections.defaultdict(list)
near = []
for day, rows in bins.items():
    for d, x, y, l in rows:
        if l[77:80] == "273":
            continue
        c = np.array([np.cos(np.deg2rad(y)), 1])
        r = (F(d) - [x, y]) * 3600 * c
        dr = np.diff(r, axis=0)
        w = np.clip(-(r[:-1] * dr).sum(1) / (dr**2).sum(1), 0, 1)
        sep = np.linalg.norm(r[:-1] + dr * w[:, None], axis=1)
        i = sep.argmin()
        if sep[i] < 300:
            near.append(
                dict(line=l, sep=sep[i], s=grid[i] + 0.08 * w[i], mjd=d, sky=[x, y])
            )
            if sep[i] < 45 and l[:12].strip():
                groups_itf[day, l[:12].strip(), l[77:80]].append(near[-1])
out = []
_, october, sky0, _ = context("T+0", load(O / "photT+0.json")[69]["psf"])
gr = [(october, sky0, 0.08)]
for (day, key, code), rows in groups_itf.items():
    t = Time([r["mjd"] for r in rows], format="mjd")
    if len(rows) < 1:
        continue
    try:
        fn = track(t, site(code))
        q = np.array([r["sky"] for r in rows])
        p = CubicSpline(grid, ps)(np.mean([r["s"] for r in rows]))
        fit = solve(p, gr + [(fn, q, 0.30)])
        out.append(dict(key=key, station=code, day=day, n=len(rows), fit=fit))
    except Exception as e:
        out.append(dict(key=key, station=code, day=day, error=str(e)))
near.sort(key=lambda r: r["sep"])
print(len(near), len(out), near[:4])
dump(O / "recheck.json", dict(counts=counts, records=near, groups=out))
