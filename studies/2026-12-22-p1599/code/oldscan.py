"""Older profile, without assigning new validation status to selected data."""

from robust import *


def compare():
    rows = load(O / "jobs_old.json")
    valid = [q for q in rows if q.get("files")]
    z = np.array(
        [np.load(W / ("post/" + q["md5sum"] + ".npz"))["scores"] for q in valid]
    )
    epoch = np.array([r["dateobs_center"][:4] for r in valid])
    out = {}
    for name, sel in [("all", epoch != ""), ("without2017", epoch != "2017")]:
        a = z[sel].copy()
        use = [q for q, g in zip(valid, sel) if g]
        for k in ["raw", "trim"]:
            if k == "trim":
                a[abs(a) > 4] = np.nan
            v = ex.score(use, a)
            mx = np.nanmax(v, axis=1)
            ix = np.nanargmax(v[0])
            score = v[0, 939]
            good = np.isfinite(a[:, 0, 939])
            label = name + k
            out[label] = dict(
                n=good.sum(),
                positive=np.sum(a[:, 0, 939] > 0),
                score=score,
                best=ix,
                bestValue=v[0, ix],
                maxima=mx,
                exceed=np.sum(mx[1:] >= score),
                curve=v[0],
                nblank=np.isfinite(mx[1:]).sum(),
            )
            print(
                label,
                out[label]["n"],
                out[label]["positive"],
                score,
                ix,
                v[0, ix],
                out[label]["exceed"],
                flush=True,
            )
    dump(O / "oldscan.json", clean(out))


if __name__ == "__main__":
    compare()
