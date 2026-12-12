from eph import *
import gzip, datetime, collections
from scipy.spatial import cKDTree

T = load()


def mj(y, m):
    return (datetime.date(y, m, 1) - datetime.date(1858, 11, 17)).days - 1


base = {(y, m): mj(y, m) for y in range(1995, 2027) for m in range(1, 13)}
D = collections.defaultdict(list)
for n, l in enumerate(gzip.open("/tmp/itf.gz", "rt", errors="ignore")):
    try:
        t = base[int(l[15:19]), int(l[20:22])] + float(l[23:32])
        x = (
            15 * int(l[32:34]) + float(l[35:37]) / 4 + float(l[38:44]) / 240 + 180
        ) % 360 - 180
        y = (int(l[45:47]) + float(l[48:50]) / 60 + float(l[51:56]) / 3600) * (
            -1 if l[44] == "-" else 1
        )
    except:
        continue
    if -150 < x < 45 and -60 < y < 30:
        D[int(t)].append((t, x, y, l))
print(n, len(D), flush=True)
out = []
for d, rr in D.items():
    pr = T(d + 0.5)
    vel = (T(d + 0.51) - T(d + 0.49)) / 0.48 * 3600
    tree = cKDTree(pr)
    a = np.array([r[:3] for r in rr])
    dist, i = tree.query(a[:, 1:])
    groups = collections.defaultdict(list)
    for j in np.where((dist < 1.2) | ((abs(a[:, 1] - 8.48) < 0.02) & (d == 58788)))[0]:
        l = rr[j][-1]
        groups[l[:12] + l[77:80]].append(j)
    for key, idx in groups.items():
        if len(idx) < 2:
            continue
        t, x, y = a[idx].T
        if np.ptp(t) < 0.006:
            continue
        v = np.polyfit((t - t.mean()) * 24, np.array([x, y]).T * 3600, 1)[0]
        if np.linalg.norm(v) > 12:
            continue
        co = np.array([np.cos(np.radians(y.mean())), 1])
        q = T(t.mean())
        sep = np.linalg.norm((q - [x.mean(), y.mean()]) * co, axis=1) * 3600
        dv = np.linalg.norm((vel - v) * co, axis=1)
        k = np.argmin(sep + dv * 500)
        if "H200024" in key or dv[k] < 0.5 * np.linalg.norm(vel[k]) + 0.1:
            out.append(
                dict(
                    key=key,
                    t=t.mean(),
                    sep=sep[k],
                    dv=dv[k],
                    k=int(k),
                    v=v.tolist(),
                    pred=vel[k].tolist(),
                    lines=[rr[j][-1] for j in idx],
                )
            )
json.dump(sorted(out, key=lambda r: r["sep"]), open("results/itf.json", "w"), indent=1)
