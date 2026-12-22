"""Image-domain motion sensitivity at displaced positions around the training path."""

from stack import *
from fit import track

short = load(O / "shortlist_central.json")[0]["approximate"]["p"]
rng = np.random.default_rng(cfg["seed"])
pts = np.array(
    [[i * 9, j * 7] for i in range(-5, 6) for j in range(-5, 6) if abs(i) + abs(j) > 1],
    float,
)
rng.shuffle(pts)
pts += rng.uniform(-0.8, 0.8, pts.shape)
pts = pts[:108]
mags = np.repeat(cfg["injection_mag"], 36)
grid = np.arange(-3, 4) * 0.25
patch = np.stack(np.meshgrid(grid, grid), -1)
raw = []
fake = []
for d, cc in [(15, "025"), (16, "025"), (17, "024")]:
    vs = anchors(True, d)
    t = Time([v["mjd"] + 75 / 86400 for v in vs], format="mjd")
    sky = track(t)(short)
    c = sky.mean(0)
    g = setup(c, 320, 250, 0.20)
    inject = {v["visit"]: np.c_[s + pts / scale(c), mags] for v, s in zip(vs, sky)}
    for inj, rows in [(None, raw), (inject, fake)]:
        a, tm, _ = build(g, d, [cc], inj=inj)
        z = difference(a)
        ref = track(Time(tm, format="mjd"))(short)
        q = xy(g, ref)
        ids = pts[:, None, None, :] + patch
        vals = get(z, q[:, None, None, None, :] + ids / 0.20)
        im = np.mean(vals, axis=0)
        if inj is None:
            _, noise = stack(z, q - q.mean(0))
        rows.append(im * np.sqrt(len(z)) / noise)
    print(d, noise, flush=True)


def judge(rows):
    z = np.stack(rows, -1)
    valid = np.all(np.isfinite(z), axis=3)
    passes = (
        valid
        & (z.min(3) >= 3)
        & (np.sort(z, axis=3)[:, :, :, 1] >= 4)
        & (z.sum(3) / np.sqrt(3) >= 7)
    )
    good = passes & (np.linalg.norm(patch, axis=-1) <= 0.6)
    out = []
    for i, p in enumerate(pts):
        if np.any(good[i]):
            reason = "pass"
        elif not valid[i, 3, 3]:
            reason = "mask or edge"
        elif np.any(passes[i]):
            reason = "offset"
        elif z[i, 3, 3].min() < 3:
            reason = "weak night " + str(15 + z[i, 3, 3].argmin())
        else:
            reason = "joint or second night"
        out.append(
            dict(
                mag=mags[i],
                shift=p,
                score=z[i, 3, 3] if valid[i, 3, 3] else None,
                result=reason,
            )
        )
    return out


from collections import Counter

a, b = judge(raw), judge(fake)
for q in [a, b]:
    for m in cfg["injection_mag"]:
        print(m, Counter(r["result"] for r in q if r["mag"] == m))
dump(O / "injections.json", dict(original=a, injected=b))
