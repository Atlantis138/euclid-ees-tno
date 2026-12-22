"""Single-exposure forced and opposite-time photometry in the old Subaru warps."""

from forced import *
from consensus import assess

control = read("2013 SE106")
times = np.array(control["mjd"])
hor = CubicSpline(times, control["sky"])
samples = {
    "SER": ("SER", 58758),
    "SEG": ("SEG", 58788),
    "Aug": ("D57992RSSP_128296p1", 57992),
    "Nov18": ("D58424GSSP_147686p0", 58424),
    "Oct": ("T+0", 58758),
    "Nov": ("NOV", 58788),
}


def frames(tag):
    key, day = samples[tag]
    path = cache / "warp" / (key + ".tar")
    ctr = tag.startswith("SE")
    with tarfile.open(path) as tar:
        for m in tar:
            if not m.name.endswith(".fits"):
                continue
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                hd = h[0].header
                t = Time(hd["DATE-AVG"], scale="tai").utc.mjd
                if int(t) != day:
                    continue
                w = WCS(h[1].header)
                c = hor(t) if ctr else coords(t)[0, 0]
                x, y = w.all_world2pix(*c, 0)
                if min(x, y, h[1].header["NAXIS1"] - x, h[1].header["NAXIS2"] - y) < 8:
                    continue
                sl = np.s_[
                    max(0, int(y) - 200) : int(y) + 201,
                    max(0, int(x) - 200) : int(x) + 201,
                ]
                a = h[1].data[sl].astype("f")
                mask = h[2].data[sl]
                var = h[3].data[sl]
                v = np.isfinite(a) & (mask & 6047 == 0) & np.isfinite(var) & (var > 0)
                rec = dict(
                    visit=m.name.split("-")[-1].split(".")[0],
                    tm=t,
                    c=c,
                    filter=hd["FILTER"],
                    exposure=hd["EXPTIME"],
                    valid=v.mean(),
                    zp=2.5 * np.log10(hd["FLUXMAG0"]),
                )
                if v.sum() < 1000:
                    yield rec, None, None
                    continue
                a = np.where(v, a - np.median(a[v]), 0)
                im = gf(a, 2.0) - gf(a, 10.0)
                im[gf(v.astype("f"), 2.0) < 0.96] = np.nan
                yield rec, im, w.slice(sl)


def analyze(tag):
    rows = []
    imgs = []
    ww = []
    loss = []
    for r, a, w in frames(tag):
        if a is None:
            loss.append(dict(r, reason="empty"))
            continue
        b = xy(w, r["c"], sh * 0.67)
        v = at(a, b.T[::-1], order=1, cval=np.nan)
        if not np.isfinite(v[0]) or np.isfinite(v[1:]).sum() < 1000 or mad(v[1:]) <= 0:
            loss.append(dict(r, reason="masked center or inadequate blanks"))
            continue
        r.update(noise=mad(v[1:]))
        rows.append(r)
        imgs.append(a)
        ww.append(w)
    n = len(rows)
    print(tag, n, "lost", len(loss), flush=True)
    if not n:
        return dict(loss=loss)
    assert len({r["visit"] for r in rows}) == n
    cc = np.array([r["c"] for r in rows])
    tm = np.array([r["tm"] for r in rows])
    weights = np.array([r["noise"] ** -2 for r in rows])
    dist = np.linalg.norm((cc[:, None, :] - cc[None, :, :]) * [3590, 3600], axis=-1)
    tx = np.r_[sh * 0.67, grid]
    stack = []
    for i, r in enumerate(rows):
        ref = dist[i] > 2.5

        def sample(j):
            return at(imgs[j], xy(ww[j], cc[i], tx).T[::-1], order=1, cval=np.nan)

        raw = sample(i)
        oth = np.array([sample(j) for j in np.flatnonzero(ref)])
        if len(oth):
            wt = weights[ref, None]
            back = np.nansum(wt * oth, axis=0) / np.sum(wt * np.isfinite(oth), axis=0)
        else:
            back = raw * np.nan
        stack.append([raw, back, raw - back])
        r["reference_n"] = int(ref.sum())
        r["scores"] = [
            (x[0] - np.nanmedian(x[1 : len(sh)])) / mad(x[1 : len(sh)])
            for x in stack[-1]
        ]
    stack = np.array(stack)
    out = dict(rows=rows, loss=loss)
    pics = {}
    early = tm < (0.5 * (tm.max() + tm.min()))
    Y1, X1 = np.mgrid[-35:36, -35:36]
    p = np.exp(-0.5 * (X1**2 + Y1**2) / 4)
    p /= p.sum()
    scale = (gf(p, 2.0) - gf(p, 10.0))[35, 35]
    g = rows[0]["filter"].lower()[0] == "g"
    meanmag = config["r"] + (0.8 if g else 0)
    inject = 10 ** (0.4 * (np.array([r["zp"] for r in rows]) - meanmag)) * scale
    for k, label in enumerate(["direct", "opposite", "difference"]):
        a = stack[:, k]
        valid = np.isfinite(a[:, 0])
        if not valid.any():
            continue
        out[label] = {}
        for title, sel in [
            ("all", valid),
            ("early", valid & early),
            ("late", valid & ~early),
        ]:
            if not sel.any():
                continue
            y = a[sel]
            w = weights[sel, None]
            avg = np.nansum(y * w, axis=0) / np.sum(np.isfinite(y) * w, axis=0)
            ok = np.isfinite(avg[: len(sh)]) & (
                np.isfinite(y[:, : len(sh)]).sum(0) >= 0.75 * len(y)
            )
            ok[0] = False
            b = avg[: len(sh)][ok]
            if not len(b):
                continue
            med = np.median(b)
            sd = mad(b)
            z = (avg - med) / sd
            sky = z[: len(sh)][ok]
            stamp = z[len(sh) :].reshape(X.shape)
            pics[label + "_" + title] = stamp
            c = np.average(cc[sel], axis=0, weights=weights[sel])
            mag = meanmag - 2.5 * np.log10(
                (avg[0] - med) / np.average(inject[sel], weights=weights[sel])
            )
            q = dict(
                n=int(sel.sum()),
                score=z[0],
                mag=mag,
                center=c,
                tm=np.average(tm[sel], weights=weights[sel]),
                nblank=len(b),
                tail=(1 + np.sum(sky >= z[0])) / (len(b) + 1),
                shape=assess(stamp),
            )
            if label != "opposite":
                q["injected"] = []
                for dm in [0, 0.5, 1]:
                    flux = np.nansum(
                        np.isfinite(y[:, : len(sh)]) * w * inject[sel, None], axis=0
                    ) / np.sum(np.isfinite(y[:, : len(sh)]) * w, axis=0)
                    zsim = sky[:500] + flux[ok][:500] * 10 ** (-0.4 * dm) / sd
                    q["injected"].append(
                        dict(
                            mag=meanmag + dm,
                            median=np.median(zsim),
                            pass_at_7=np.sum(zsim >= 7),
                            n=len(zsim),
                            loss_at_7=np.flatnonzero(zsim < 7),
                        )
                    )
            print(
                label,
                title,
                q["n"],
                np.round(
                    [
                        q["score"],
                        q["mag"],
                        *q["shape"]["offset_en"],
                        q["shape"]["sigma"],
                        q["tail"],
                    ],
                    4,
                ),
                flush=True,
            )
            out[label][title] = q
        if label == "difference" and {"early", "late"} <= out[label].keys():
            f = out[label]["early"]
            l = out[label]["late"]
            dh = 24 * (l["tm"] - f["tm"])
            motion = residual(np.array([l["center"]]), np.array([f["center"]]))[0]
            error = np.subtract(l["shape"]["offset_en"], f["shape"]["offset_en"])
            out["comparison"] = dict(
                hours=dh, expected=motion, measured=motion + error, error=error
            )
    np.savez_compressed(W / ("sub_" + tag + ".npz"), **pics)
    return out


if __name__ == "__main__":
    for tag in cmd:
        if not tag.startswith("SE"):
            ctrl = "SER" if tag in ["Aug", "Oct"] else "SEG"
            s = load(R / ("sub_" + ctrl + ".json"))["difference"]["all"]
            assert s["score"] >= 7 and np.linalg.norm(s["shape"]["offset_en"]) < 0.6
        save("sub_" + tag, clean(analyze(tag)))
