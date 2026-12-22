"""Post-hoc systematics, including relative registration on compact field sources."""

from vet import *
import fit
import sep
from scipy.spatial import cKDTree


def sources(r):
    f = W / "corr" / r["id"]
    h, w, p, rec = meta(f)
    data = np.ascontiguousarray(h[1].read(), dtype="f")
    bad = ((h[2].read() & 1951) != 0) | ~np.isfinite(data)
    bg = sep.Background(data, mask=bad)
    err = bg.globalrms
    bg.subfrom(data)
    det = sep.extract(data, 6, err=err, mask=bad)
    m = (
        (det["flag"] == 0)
        & (det["a"] < 5)
        & (det["b"] > 0.85)
        & (det["a"] < 1.55 * det["b"])
        & (det["peak"] > 12 * err)
    )
    x, y, flag = sep.winpos(data, det["x"][m], det["y"][m], 2.0, mask=bad)
    sky = w.all_pix2world(np.c_[x, y][flag == 0], 0)
    return sky[np.isfinite(sky).all(1)]


def relative(rows):
    ref = sources(rows[0]["frames"][0])
    c = ref.mean(0)
    idx = cKDTree((ref - c) * scale(c))
    res = []
    for night in rows:
        stats = []
        for f in night["frames"]:
            q = sources(f)
            dist, ix = idx.query((q - c) * scale(c))
            sel = dist < 0.35
            d = (q[sel] - ref[ix[sel]]) * scale(c)
            if len(d) < 6:
                continue
            shift = np.median(d, axis=0)
            stats.append(
                dict(
                    id=f["id"],
                    n=len(d),
                    offset=shift,
                    scatter=np.median(abs(d - shift), axis=0) * 1.4826,
                )
            )
        res.append(
            dict(
                n=len(stats),
                median=(
                    np.median([x["offset"] for x in stats], axis=0)
                    if stats
                    else [0.0, 0.0]
                ),
                frames=stats,
            )
        )
        print(res[-1]["n"], res[-1]["median"], flush=True)
    return res


def refits(rows, registered):
    z = load(O / "fit_link.json")
    raw = load(O / "vis.json")
    audit = load(O / "audit.json")
    match = {v["id"]: v["jd"] for v in audit["frames"] if v["offset_mas"] is not None}
    cen = np.array(
        [
            v[-2:]
            for v in sorted(
                (v for v in raw["data"] if v[0] in match), key=lambda v: match[v[0]]
            )
        ]
    )
    assert len(cen) == 10
    obs = fit.y.copy()
    out = {}
    for mode in ["baseline", "direct", "motion", "register", "fresh_vis", "both"]:
        col = (
            "direct"
            if mode == "both"
            else mode if mode in ["motion", "direct"] else "psf"
        )
        if mode in ["both", "fresh_vis"]:
            fit.y[:-1] = fit.vector(*cen.T) @ fit.tan * fit.AS
        else:
            fit.y[:] = obs
        gr = []
        for r, x in zip(rows, registered):
            q = np.array(r[col]["radec"])
            if mode == "register":
                q -= np.array(x["median"]) / scale(q)
            gr.append((track(Time([r["mjd"]], format="mjd")), q[None], 0.08))
        sol = solve(z["p"], gr)
        out[mode] = sol
        print(mode, sol["p"][4:], sol["el"], sol["chi2"], flush=True)
    fit.y[:] = obs
    return out


if __name__ == "__main__":
    control = relative(load(O / "control_vet.json"))
    rows = load(O / "hold.json") + load(O / "training.json")
    rel = relative(rows)
    dump(O / "registration.json", dict(control=control, target=rel))
    dump(O / "alternates.json", refits(rows, rel))
