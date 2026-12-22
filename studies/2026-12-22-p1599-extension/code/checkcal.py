"""Repeat the DECam calibration with split Gaia fields in an isolated cache."""

import decsky as dc
from gaia_check import *
from consensus import stack, mad, summary


def main():
    out = {}
    src = np.vstack([catalog(i) for i in range(len(ranges))])
    out["catalog"] = [len(dc.stars("old")), len(src)]
    initial = dc.stars
    dc.stars = lambda name: src if name == "old" else initial(name)
    dc.W = W / "split"
    (dc.W / "meas").mkdir(parents=True, exist_ok=True)
    for k in ["decam", "reference", "gaia"]:
        if not (dc.W / k).exists():
            (dc.W / k).symlink_to((W / k).resolve())
    for stage in ["ctrl", "new", "prior"]:
        refs = load(R / ("refs_" + stage + ".json"))
        scores = load(R / ("dec_" + stage + ".json"))
        rows = []
        info = []
        for q, r in zip(refs, scores):
            assert q["expnum"] == r["expnum"]
            if stage == "prior" and q["source"] != "old":
                z = r
                path = W
            else:
                z = dc.measure(q)
                path = dc.W
                info.append(
                    dict(
                        expnum=q["expnum"],
                        old=r["cal"],
                        new=z["cal"],
                        previous_error=r.get("error"),
                        error=z.get("error"),
                    )
                )
            if "error" in z or z["cal"]["n"] < 4 or z["source"] == "late":
                continue
            if stage != "prior" and z["band"] not in "riz":
                continue
            rows.append((z, path))
        res = dict(rows=info, expnum=[r["expnum"] for r, _ in rows])
        for kind in ["raw", "diff"]:
            w = np.array(
                [r["response" if kind == "raw" else "dresponse"] for r, _ in rows]
            )
            w = np.minimum(w, 3 * np.median(w))
            if stage != "prior":
                w[:] = 1
            early = np.array(
                [
                    (
                        r["source"] == "old"
                        if stage == "prior"
                        else r["mid"] < Time("2013-11-01").mjd
                    )
                    for r, _ in rows
                ]
            )
            if stage == "ctrl":
                early = np.arange(len(rows)) < len(rows) // 2
            v = np.stack(
                [
                    np.load(path / "meas" / f"{r['expnum']}.npz")[kind]
                    for r, path in rows
                ]
            )
            stats = {}
            for key, m in [
                ("all", np.ones(len(w), bool)),
                ("early", early),
                ("late", ~early),
            ]:
                st = stack(v[m], w[m])
                ok = (np.isfinite(v[m]).sum(0) >= 0.7 * m.sum()) & np.isfinite(st)
                ok[0] = False
                stats[key] = dict(
                    n=m.sum(), score=(st[0] - np.median(st[ok])) / mad(st[ok])
                )
            res[kind] = stats
            if stage == "ctrl":
                assert stats["all"]["score"] >= 7
        out[stage] = res
        print(stage, len(rows), res["raw"], res["diff"], flush=True)
    save("checkcal", clean(out))


if __name__ == "__main__":
    main()
