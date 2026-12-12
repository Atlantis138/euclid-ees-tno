from eph import *
from matplotlib.path import Path as Poly
import glob, collections

T = load()
out = []
for fn in glob.glob("/tmp/MegaPrime*.csv") + glob.glob("/tmp/HSC*.csv"):
    for r in csv.DictReader(open(fn)):
        t = float(r["time_bounds_lower"])
        q = T(t)[:72]
        q[:, 0] %= 360
        c = np.fromstring(r["position_bounds"][8:], sep=" ").reshape(-1, 2)
        c[:, 0] = (c[:, 0] - q[36, 0] + 180) % 360 - 180 + q[36, 0]
        hit = Poly(c).contains_points(q)
        if hit.any():
            out.append(dict(r, idx=np.where(hit)[0].tolist()))
json.dump(out, open("results/cadc.json", "w"))
print(
    len(out),
    collections.Counter(
        (r["proposal_id"], r["energy_bandpassName"]) for r in out if 36 in r["idx"]
    ),
)
print(
    [
        (
            r["productID"],
            int(float(r["time_bounds_lower"])),
            r["time_exposure"][:4],
            len(r["idx"]),
        )
        for r in out
        if float(r["time_exposure"]) > 100
    ][:20]
)
