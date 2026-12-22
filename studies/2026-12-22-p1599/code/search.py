from scan import *


def clean(z):
    return json.loads(
        json.dumps(z, default=lambda x: x.tolist())
        .replace("-Infinity", "null")
        .replace("Infinity", "null")
        .replace("NaN", "null")
    )


def trial(a, gr, d, angle, rate):
    theta = np.radians(angle)
    c, s = np.cos(theta), np.sin(theta)
    delta = rate * d @ np.array([[c, -s], [s, c]])
    z, norm, num = stack(a, delta, gr)
    mn = np.minimum(z[1], z[2])
    ok = np.isfinite(mn) & np.isfinite(z[3]) & np.isfinite(z[4])
    ok &= (z[0] >= 7) & (mn >= 4) & (np.minimum(z[3], z[4]) >= 2)
    v = np.where(ok, mn, -np.inf)
    peak = (maximum_filter(v, size=9) == v) & ok
    out = []
    for y, x in np.argwhere(peak):
        vals = sample(a, delta + [2 * x, 2 * y])
        if np.sum(vals > 0) * 2 <= np.isfinite(vals).sum():
            continue
        out.append(
            dict(
                rank=mn[y, x],
                xy=[2 * x, 2 * y],
                rate=rate,
                z=z[:, y, x],
                count=num[:, y, x],
            )
        )
    return out, dict(
        rate=rate,
        area=np.sum(np.isfinite(mn)) * (2 * pix / 60) ** 2,
        ngate=peak.sum(),
        n=len(out),
        norm=norm,
        max_joint=np.nanmax(z[0]),
    )


def merge(rows):
    res = []
    for r in sorted(rows, key=lambda r: -r["rank"]):
        if all(np.linalg.norm(np.subtract(r["xy"], e["xy"])) > 6 for e in res):
            res.append(r)
    return res


def search(k, inject=None):
    a, w, info = read(k, inject)
    cal(a, info)
    gr = groups(info)
    p = load(O / (k + ".json"))["state"] if not k.startswith("SE") else None
    b, d = motion(w, info, p)
    trials = {}
    for angle in ([0] if inject else [0] + cfg["control_angles_deg"]):
        rows = []
        stats = []
        for rate in np.arange(94, 107, 3) / 100:
            q, stat = trial(a, gr, d, angle, rate)
            rows += q
            stats.append(stat)
        leads = merge(rows)
        for r in leads:
            r["sky"] = w.all_pix2world([r["xy"]], 0)[0]
        print(
            k,
            angle,
            len(leads),
            [
                (round(float(r["rank"]), 1), round(float(r["z"][0]), 1))
                for r in leads[:4]
            ],
            stats[0]["area"],
            flush=True,
        )
        trials[str(angle)] = dict(leads=leads, stats=stats)
    return clean(dict(key=k, info=info, center=b, offsets=d, trials=trials))


if __name__ == "__main__":
    for name in cmd:
        while not (O / (name + ".json")).exists() and not name.startswith("SE"):
            time.sleep(5)
        if not name.startswith("SE") and not load(O / (name + ".json")).get("rows"):
            continue
        dump(O / ("search" + name + ".json"), search(name))
