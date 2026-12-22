"""Independent ephemeris, index and linkage arithmetic. No data selection."""

from vet import *
from fit import site, predict, SUBARU
from distant import coords, names
from collections import Counter

rows = load(O / "hold.json") + load(O / "training.json")
z = load(O / "fit_link.json")
ts = Time([f["mjd"] for r in rows for f in r["frames"]], format="mjd")
p = z["p"]
full = predict([p], ts)[0]
short_ephem = np.concatenate([track(Time(r["epochs"], format="mjd"))(p) for r in rows])
test_date = Time([cfg["ref"]])
actual = track(test_date)(p)[0]
near = []
for r in [load(O / "control_vet.json")[0]] + rows:
    t = Time(r["mjd"], format="mjd")
    q = coords(t, SUBARU)
    dist = np.linalg.norm(
        residual(q, np.broadcast_to(r["psf"]["radec"], q.shape)), axis=1
    )
    j = dist.argmin()
    near.append(dict(closest=names[j], sep=dist[j], n600=int(sum(dist < 600))))
delta = []
for d, r in enumerate(rows, 14):
    indexrows = anchors(True, d)
    assert len(r["frames"]) == len(indexrows)
    for f, q in zip(r["frames"], indexrows):
        assert (
            f["id"].startswith(str(q["visit"]) + "-")
            and f["exp"] == q["exptime"] == 150
        )
        delta.append((f["mjd"] - q["mjd"]) * 86400 - 75)
det = next(
    a
    for a in load(A / "data/phase1_tracks.json")["tracks"]
    if a.get("name") == "P1-589"
)
mags = [a["mag"] for a in det["dets"]]
assert len(mags) == 3
gr = groups(rows)
profiles = load(O / "profile.json")
old = load(O / "itf.json")["leads"]
first = load(O / "screen.json")["passing"]
out = []
for i in first:
    r = old[i]
    a = np.array(r["obs"])
    fn = track(Time(a[:, 0], format="mjd"), site(r["key"][-3:]))
    err = np.array(
        [
            np.linalg.norm(residual(fn(j["p"]), a[:, 1:]), axis=1).mean()
            for j in profiles
        ]
    )
    j = int(err.argmin())
    fit = solve(profiles[j]["p"], gr + [(fn, a[:, 1:], 0.30)], fast=True)
    out.append(
        dict(
            key=r["key"],
            index=i,
            near_node=err[j],
            s=profiles[j]["s"],
            chi2=fit["chi2"],
            converged=fit["converged"],
            dof=fit["dof"],
            maxz=fit["maxz"],
        )
    )
out.sort(key=lambda x: x["chi2"])
res = dict(
    trial_ITF=out,
    distant=near,
    oct16_11UTC=actual,
    integration_max_arcsec=np.abs(residual(full, short_ephem)).max(),
    hsc_max_index_timing_s=np.max(abs(np.array(delta))),
    stack_mags=mags,
    mean=np.mean(mags),
    differences=(
        np.array([r["direct"]["params"][:2] for r in rows])
        - np.array([r["psf"]["params"][:2] for r in rows])
    ),
    itf_converged=sum(r["converged"] for r in out),
)
dump(O / "consistency.json", res)
print(
    {k: v for k, v in res.items() if k != "trial_ITF"},
    out[0],
    next(a for a in out if a["index"] == 55),
)
