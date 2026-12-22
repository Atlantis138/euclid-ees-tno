"""Three locked ephemerides, no pixel recentering, matched local circular displacements."""

from coincidence import *
from noir import settings

rng = np.random.default_rng(cfg["seed"])
ang = rng.uniform(0, 2 * np.pi, 1400)
radius = np.sqrt(rng.uniform(25, 90**2, len(ang)))
offsets = np.vstack([[0.0, 0.0], np.c_[np.sin(ang), np.cos(ang)] * radius[:, None]])


def states():
    return np.array(
        [load(O / "orbits.json")[k]["p"] for k in ["2019_None_0.08"]]
        + [state_at(), load(O / "orbits.json")["2017_None_0.08"]["p"]]
    )


def sampleone(q, par):
    out = np.full((len(par), len(offsets)), np.nan, "f")
    for fn in q.get("files", []):
        with fits.open(W / fn) as hd:
            h = hd[1].header
            w = WCS(h).celestial
            jd = (
                Time(hd[0].header["DATE-OBS"]).jd
                + float(hd[0].header["EXPTIME"]) / 172800
            )
            fn = track(Time([jd], format="jd"), W84)
            coords = np.array([fn(p)[0] for p in par])
            x, y = w.all_world2pix(
                *(
                    coords[:, None]
                    + offsets[None] / [3600 * np.cos(np.radians(coords[0, 1])), 3600]
                ).transpose(2, 0, 1),
                0,
                quiet=True
            )
            ok = (
                (x[:, 0] > 18)
                & (x[:, 0] < h["NAXIS1"] - 19)
                & (y[:, 0] > 18)
                & (y[:, 0] < h["NAXIS2"] - 19)
            )
            if not ok.any():
                continue
            i, j = max(0, int(x[ok].min()) - 40), max(0, int(y[ok].min()) - 40)
            a = (
                hd[1]
                .section[j : int(y[ok].max()) + 41, i : int(x[ok].max()) + 41]
                .astype("f")
            )
            a -= np.nanmedian(a)
            sig = np.clip(h.get("FWHM", 4), 3, 9) / 2.355
            sm = gf(a, sig) - gf(a, 14)
            sm[:16] = sm[-16:] = np.nan
            sm[:, :16] = sm[:, -16:] = np.nan
            values = at(sm, [y - j, x - i], order=1, cval=np.nan)
            for k in np.where(ok)[0]:
                v = values[k]
                if np.isfinite(v[0]):
                    out[k] = (v - np.nanmedian(v[1:])) / mad(v[1:])
    return out


def samplejob(q):
    path = W / ("fixed/" + q["md5sum"] + ".npy")
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        np.save(path, sampleone(q, states()))
    return np.load(path)


def score(a, rows):
    n = np.isfinite(a).sum(0)
    weights = np.array([settings["weights"][q["ifilter"][0]] for q in rows])[:, None]
    ok = (n >= np.ceil(0.8 * n[0])) & (n >= 2)
    s = np.nansum(weights * np.clip(a, -4, 4), 0) / np.sqrt(
        (weights**2 * np.isfinite(a)).sum(0)
    )
    s[~ok] = np.nan
    z = (s - np.nanmedian(s[1:])) / mad(s[1:])
    nb = int(np.isfinite(z[1:]).sum())
    return dict(
        n=int(n[0]),
        z=z[0],
        positive=int(np.sum(a[:, 0] > 0)),
        nblank=nb,
        tail=(1 + np.sum(z[1:] >= z[0])) / (1 + nb) if np.isfinite(z[0]) else None,
    )


def main(tag):
    rows = load(O / ("jobs_" + tag + ".json"))
    files = [v for v in rows if v.get("files")]
    if not files:
        return
    system()
    arr = np.stack(list(Pool(2).map(samplejob, files)))
    out = []
    for j, k in enumerate(["October", "index643", "refitted"]):
        use = np.isfinite(arr[:, j, 0])
        a = arr[use, j]
        labels = [v for i, v in enumerate(files) if use[i]]
        if len(a) < 4:
            out.append(dict(label=k, n=len(a)))
            continue
        sel = (
            np.arange(len(a)) < len(a) // 2
            if tag != "recent"
            else np.array([v["caldat"] < "2023" for v in labels])
        )
        allsc = score(a, labels)
        halves = [score(a[g], [r for r, b in zip(labels, g) if b]) for g in [sel, ~sel]]
        out.append(
            dict(
                label=k,
                summary=allsc,
                halves=halves,
                frames=[q["md5sum"] for q in labels],
                values=a[:, 0],
            )
        )
        print(tag, k, allsc, [v["z"] for v in halves], flush=True)
    dump(O / ("fixed_" + tag + ".json"), clean(out))


if __name__ == "__main__":
    for tag in cmd:
        main(tag)
