"""Fixed-track test, December 30-31 UTC only."""

from scan import *
from chip import find_ccd, HOST


def download(r):
    key = r["md5sum"]
    try:
        h = load(
            fetch(
                "decam/" + key + ".json",
                HOST + "/api/header/" + key + "/",
                params={"format": "json"},
            )
        )
        ra, de = r["sky"]
        pad = min(195, 4 * r["sigma"][1] + 25)
        chips = find_ccd(
            h,
            dict(
                ra_deg=ra,
                dec_deg=de,
                operational_major_arcsec=0,
                alternate_radec_deg={"a": [ra, de]},
            ),
            pad,
        )
        result = dict(r, chips=chips, files=[])
        for chip in chips:
            if chip["edge_distance_arcsec"] > pad:
                continue
            fn = f"decam/{key}-{chip['hdu']}.fits"
            f = fetch(
                fn,
                HOST + "/api/retrieve/" + key + "/",
                params={"hdus": "0," + str(chip["hdu"])},
                timeout=120,
            )
            with fits.open(f) as hd:
                assert len(hd) > 1
            result["files"].append(fn)
        print(key, len(chips), flush=True)
        return result
    except Exception as e:
        print(key, repr(e)[:120], flush=True)
        return dict(r, error=str(e)[:120])


def test(tag, rows):
    phi = np.random.default_rng(cfg["seed"]).uniform(0, 2 * np.pi, 5000)
    radius = np.sqrt(np.linspace(25, 70**2, len(phi)))
    offsets = np.vstack([[0.0, 0.0], np.c_[np.cos(phi), np.sin(phi)] * radius[:, None]])
    out = {}
    for b in "rzg":
        vals = []
        labels = []
        for r in rows:
            if r["ifilter"][0] != b:
                continue
            for f in r.get("files", []):
                with fits.open(W / f) as hd:
                    a = hd[1].header
                    w = WCS(a).celestial
                    x, y = w.all_world2pix(
                        np.array(r["sky"]) + offsets / [3583, 3600], 0
                    ).T
                    i, j = max(0, int(x[0]) - 360), max(0, int(y[0]) - 360)
                    data = hd[1].section[j : j + 720, i : i + 720].astype("f")
                    if not data.size:
                        continue
                    data -= np.nanmedian(data)
                    sm = gf(data, np.clip(a.get("FWHM", 4), 3, 9) / 2.355) - gf(
                        data, 14
                    )
                    v = at(sm, [y - j, x - i], order=1, cval=np.nan)
                    if np.isfinite(v[0]):
                        vals.append((v - np.nanmedian(v[1:])) / mad(v[1:]))
                        labels.append(f)
                        break
        if not vals:
            out[b] = dict(n=0)
            continue

        def score(s):
            u = np.mean(s, axis=0)
            return (u - np.nanmedian(u[1:])) / mad(u[1:])

        z = score(vals)
        ok = np.isfinite(z[1:])
        bl = z[1:][ok]
        halves = [score(vals[i::2])[0] for i in range(2)] if len(vals) > 1 else []
        out[b] = dict(
            n=len(vals),
            score=z[0],
            labels=labels,
            individual=np.array(vals)[:, 0],
            halves=halves,
            nblank=len(bl),
            tail=(1 + np.sum(bl >= z[0])) / (len(bl) + 1),
            control_scores=bl[:500],
        )
        print(tag, b, len(vals), z[0], halves, len(bl), out[b]["tail"], flush=True)
    return out


if __name__ == "__main__":
    data = load(root.parent / "2026-12-22-p1589/results/aux_jobs.json")
    profile0 = load(O / "family.json")["nominal"]["0.2"]["p"]
    for tag in ("control", "target"):
        tasks = []
        for q in data[tag][:22]:
            r = {
                k: q[k]
                for k in ["md5sum", "archive_filename", "ifilter", "mjd", "OBJECT"]
            }
            r["sky"] = (
                q["sky"]
                if tag == "control"
                else track(Time([r["mjd"]], format="mjd"), W84)(profile0)[0]
            )
            tasks.append(dict(r, sigma=[0, 0]))
        rows = list(Pool(3).map(download, tasks))
        dump(O / ("aux_" + tag + ".json"), dict(jobs=rows, scores=test(tag, rows)))
