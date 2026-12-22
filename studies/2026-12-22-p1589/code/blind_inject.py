"""Local proposal recovery. Select peaks and rank all velocities without input labels."""

from search import *
from fit import track
from collections import Counter

rng = np.random.default_rng(5892028)
mags = np.repeat(cfg["injection_mag"], 36)
anchor = load(O / "shortlist_central.json")[0]["proposal"]
a = load(O / "scan_central.json")["tests"][0]
gs, ts, _ = read("central")
c = gs[0][0]
pred, pars = motions("central", gs, ts)
df = (pred - pred[:, :1]) * scale(c)
idx = np.unique(np.round(df[:, 2] / 0.2), axis=0, return_index=True)[1]
df, pars = df[idx], pars[idx]
assert len(df) == a["templates"]
d0 = (np.array(anchor["path"][2]) - anchor["path"][0]) * scale(c)
bank = np.flatnonzero(np.linalg.norm(df[:, 2] - d0, axis=1) < 3)
sel = rng.choice(bank, len(mags))
offset = np.array(
    [(i * 12, j * 12) for i in np.arange(-5.5, 6, 1) for j in range(-4, 5)]
)
rng.shuffle(offset)
offset += rng.uniform(-1.0, 1.0, offset.shape)
centers = anchor["sky"] + offset / scale(c)
actual = centers[:, None] + df[sel] / scale(c)


def prep(inject):
    maps = []
    for k, (day, chips, g) in enumerate(plan("central")):
        mid = np.round(xy(g, anchor["path"][k]))
        sub = setup(skyxy(g, mid), 392, 320, 0.25)
        sources = None
        if inject:
            times = Time(ts[k], format="mjd")
            fn = track(Time([times.mjd.mean(), *times.mjd], format="mjd"))
            paths = np.array([fn(pars[i]) for i in sel])
            sky = actual[:, k, None] + paths[:, 1:] - paths[:, :1]
            sources = {
                v["visit"]: np.c_[sky[:, j], mags]
                for j, v in enumerate(anchors(True, day))
            }
        images, t, info = build(sub, day, chips, inj=sources)
        assert np.max(abs(t - ts[k])) < 1e-7
        z, sig = stack(
            difference(images), (t - t.mean())[:, None] * 24 * a["vel"] / 0.25, 5
        )
        maps.append((sub, z * sig / a["noise"][k]))
    return maps


def proposals(maps):
    g0, z0 = maps[0]
    first = np.nan_to_num(z0, nan=-100)
    y, x = np.where((first >= 3) & (first == maximum_filter(first, 5)))
    sky = skyxy(g0, np.c_[x, y])
    values = [np.broadcast_to(first[y, x][:, None], (len(x), len(df)))]
    for k, (g, z) in enumerate(maps[1:], 1):
        pix = xy(g, sky)[:, None, :] + df[:, k] / scale(c) * scale(g[0]) / 0.25
        values.append(sample(z, pix))
    val = np.stack(values, -1)
    ok = (np.sort(val, axis=2)[:, :, 1] >= 4) & (val.sum(2) / np.sqrt(3) >= 7)
    stat = np.where(ok, val.min(2), -100)
    best = stat.argmax(1)
    result = []
    for i, p in enumerate(actual):
        near = np.flatnonzero(np.linalg.norm((sky - p[0]) * scale(c), axis=1) <= 0.6)
        forced = [
            float(sample(z, xy(g, p[k])[None])[0]) for k, (g, z) in enumerate(maps)
        ]
        reason = "no first-night peak" if not len(near) else "weak scores"
        best_err = None
        for j in near:
            path = sky[j] + df / scale(c)
            errors = np.linalg.norm((path - p) * scale(c), axis=-1).max(1)
            b = best[j]
            if stat[j, b] < 3:
                continue
            best_err = errors[b]
            if best_err <= 0.6:
                reason = "pass"
                break
            reason = (
                "wrong top velocity"
                if np.any((stat[j] >= 3) & (errors <= 0.6))
                else "offset or weak night"
            )
        if reason != "pass" and not np.isfinite(forced).all():
            reason = "mask or edge"
        result.append(
            dict(
                mag=mags[i],
                offset=offset[i],
                template=sel[i],
                truth=p,
                forced=[q if np.isfinite(q) else None for q in forced],
                result=reason,
                max_error=best_err,
            )
        )
    return dict(n_peaks=len(sky), n_gates=int((stat.max(1) >= 3).sum()), samples=result)


out = dict(seed=5892028, draw_bank=len(bank), search_bank=len(df))
for label in ["original", "injected"]:
    r = proposals(prep(label == "injected"))
    out[label] = r
    print(
        label,
        [
            Counter(j["result"] for j in r["samples"] if j["mag"] == m)
            for m in cfg["injection_mag"]
        ],
        flush=True,
    )
dump(O / "blind_inject.json", out)
