"""Fixed opportunity test. A DR10 coadd can contain older exposures and attenuate their flux."""

from peak import *
from difference import *
from stamps import measure, combine
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

band_response["Y"] = 0.35


def stars():
    sql = "SELECT ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE ra BETWEEN 3.4 AND 10 AND dec BETWEEN 4.2 AND 6.7 AND ruwe < 1.4 AND phot_g_mean_mag BETWEEN 16 AND 20 AND pmra IS NOT NULL AND bp_rp BETWEEN 0.5 AND 1.6"
    f = query(
        "gaia/old.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
        timeout=90,
    )
    return np.loadtxt(f, delimiter=",", skiprows=1)


def run():
    jobs = [r for r in load(R / "opportunities.json") if r.get("files")]
    days = sorted({int(r["mjd"]) for r in jobs})
    refs = []
    for j, r in enumerate(jobs):
        r["group"] = days.index(int(r["mjd"])) % 2
        copy = dict(r)
        if r["ifilter"][0] == "Y":
            copy["ifilter"] = "r"
        refs.append(
            reference((j, copy, dict(position=r["sky"], tangent=[0, 0]), False))
        )
        print(j, refs[-1].get("key"), flush=True)
        save("old_templates", refs)
    cat = stars()
    ls = sum(
        list(Pool(2).map(process, [(r, ref, cat) for r, ref in zip(jobs, refs)])), []
    )
    save("old_maps", ls)
    return jobs, ls


def test(jobs, ls):
    rng = np.random.default_rng(par["seed"])
    phi = rng.uniform(0, 2 * np.pi, 5000)
    shifts = np.vstack(
        [
            [0, 0],
            np.sqrt(rng.uniform(25, 2500, len(phi)))[:, None]
            * np.c_[np.cos(phi), np.sin(phi)],
        ]
    )
    rows = []
    data = []
    stamps = []
    yy, xx = np.mgrid[-20:21, -20:21]
    for item in jobs:
        r = next((r for r in ls if r["id"] == item["md5sum"] and "response" in r), None)
        if not r:
            continue
        pos = track(Time([r["mjd"]], format="mjd"), W84)(peak())[0]
        w = WCS(fits.getheader(D / "requests" / r["template"])).celestial
        xy = w.all_world2pix(pos + shifts / scale(pos), 0)
        z = np.load(D / "maps" / r["path"])["z"]
        vals = at(z, xy.T[::-1], order=1, cval=np.nan)
        if not np.isfinite(vals[0]):
            continue
        data.append(vals)
        stamps.append(at(z, [yy + xy[0, 1], xx + xy[0, 0]], order=1, cval=np.nan))
        rows.append(
            dict(
                id=r["id"],
                position=pos,
                mjd=r["mjd"],
                response=r["response"],
                band=r["band"],
                value=vals[0],
                previous=item["previous"],
                group=r["group"],
            )
        )
    Z = np.array(data)
    resp = np.array([r["response"] for r in rows])
    w = np.minimum(resp, 3 * np.median(resp))
    early = np.array([r["mjd"] < 58500 for r in rows])
    new = np.array([not r["previous"] for r in rows])
    a = np.array([r["group"] == 0 for r in rows])
    groups = dict(All=w > 0, A=a, B=~a, New=new, Old=early, June=~early)
    eligible = np.logical_and.reduce(
        [np.isfinite(Z[sel]).sum(0) >= 0.7 * sel.sum() for sel in [a, ~a, w > 0]]
    )
    idx = np.flatnonzero(eligible[1:])[:500] + 1
    result = dict(rows=rows, groups={}, shifts=shifts[idx])
    fig, axes = plt.subplots(1, 4, figsize=(10, 2.6), layout="constrained")
    for label, sel in groups.items():
        if not sel.sum():
            result["groups"][label] = dict(n=0)
            continue
        good = idx[np.isfinite(Z[sel][:, idx]).sum(0) >= 0.7 * sel.sum()]

        def calc(x):
            return np.nansum(np.clip(x, -4, 4) * w[sel, None], 0) / np.sqrt(
                np.sum(np.isfinite(x) * w[sel, None] ** 2, 0)
            )

        raw = calc(Z[sel])
        med, sig = np.nanmedian(raw[good]), mad(raw[good])
        score = (raw - med) / sig
        exceed = sum(score[good] >= score[0])
        ndate = len({int(r["mjd"]) for r, s in zip(rows, sel) if s})
        result["groups"][label] = dict(
            n=sum(sel),
            dates=ndate,
            score=score[0],
            higher=exceed,
            tail=(exceed + 1) / (len(good) + 1),
            blank=score[good],
            expected=np.median((calc(Z[sel][:, good] + resp[sel, None]) - med) / sig),
        )
        print(label, sum(sel), ndate, len(good), score[0], exceed, flush=True)
        if label in ["All", "A", "B", "New"]:
            ax = axes[["All", "A", "B", "New"].index(label)]
            cut = combine(np.array(stamps)[sel], w[sel])
            ax.imshow(cut, cmap="gray", vmin=-2, vmax=6, origin="lower")
            ax.add_patch(plt.Circle((20, 20), 4, color="#ffb344", fill=False))
            ax.set(xticks=[], yticks=[], title=f"{label} · {sel.sum()} frames")
    save("old_test", result)
    fig.savefig(R / "old_test.png", dpi=145)


if __name__ == "__main__":
    test(*run())
