from fit import *
from itf import parse
import gzip

lst = load(O / "itf.json")["leads"]
s = load(O / "link_itf.json")["tests"]
threshold = 25 + load(O / "family.json")["nominal"]["None"]["chi2"]
accept = [
    r
    for r in s
    if r.get("chi2", 1e6) < threshold
    and r["chi2"] < 3 * r["dof"]
    and r["maxz"] < 4
    and r["el"][0] > 0
    and 15 <= r["p"][4] <= 150
    and abs(r["p"][5]) <= 11
]
print(len(accept))
cand = []
for r in accept:
    if np.linalg.norm(r["p5_res"]) < 10 or r["el"][3] > 20:
        q = lst[r["index"]]
        a = np.array(q["obs"])
        fn = track(Time(a[:, 0], format="mjd"), site(r["key"][-3:]))
        alt = [solve(r["p"], [(fn, a[:, 1:], 0.30)], sd=sd) for sd in [0.2, 0.5]]
        print(
            r["key"],
            r["p"][4:],
            r["chi2"],
            q["lines"][0],
            r["el"][3],
            [z["chi2"] for z in alt],
            flush=True,
        )
        cand.append(
            dict(
                row=r["index"],
                key=r["key"],
                noP5=r["chi2"],
                at02=alt[0]["chi2"],
                at05=alt[1]["chi2"],
            )
        )


def spacecraft():
    # Satellite second records contain observer positions instead of sky coordinates.
    ref = np.array(t["stack_points"])
    hist = []
    for l in gzip.open(W / "itf.txt.gz", "rt", errors="replace"):
        if l[77:80] != "273" or l[14] != "S" or l[15:22] != "2023 12":
            continue
        try:
            d, x, y1 = parse(l)
        except ValueError:
            continue
        dt = (d + 2400000.5 - ref[0, 0]) / (ref[-1, 0] - ref[0, 0])
        if not -3 < dt < 4:
            continue
        pred = ref[0, 1:] + dt * (ref[-1, 1:] - ref[0, 1:])
        hist.append((np.linalg.norm(([x, y1] - pred) * [3577, 3600]), l.rstrip()))
    return dict(total=len(hist), closest=sorted(hist)[:10])


dump(
    O / "screen.json",
    dict(
        initial=len(lst),
        fits=len(s),
        passing=[r["index"] for r in accept],
        check=cand,
        satellite=spacecraft(),
    ),
)
