from forced import *
import sep


def footprint():
    c = coords(59139.45)[0, 0]
    z = warp(("check20", *c, 10, "R", False))
    out = []
    if "rows" in z:
        with tarfile.open(W / "warp/check20.tar") as tf:
            for r in z["rows"]:
                t = r["mjd"]
                if int(t) != 59139:
                    continue
                with fits.open(io.BytesIO(tf.extractfile(r["id"]).read())) as h:
                    a = h[1].data
                    v = (
                        np.isfinite(a)
                        & (h[2].data & 6047 == 0)
                        & np.isfinite(h[3].data)
                        & (h[3].data > 0)
                    )
                    coord = coords(t)[0, 0]
                    x, y = WCS(h[1].header).all_world2pix(coord[None], 0)[0]
                    out.append(
                        dict(
                            r,
                            pred=coord,
                            xy=[x, y],
                            edge=min(x, y, a.shape[1] - x, a.shape[0] - y),
                            valid=int(v.sum()),
                            pixels=v.size,
                        )
                    )
    print(len(out), [r["valid"] for r in out], flush=True)
    save("coverage20", dict(output=z, claims=out))


def sky(k):
    rows = load(R / ("sub_" + k + ".json"))
    js = (
        {"early": rows["direct"]["early"], "late": rows["direct"]["late"]}
        if len(rows["rows"]) > 1
        else {"all": rows["direct"]["all"]}
    )
    b = "r" if k in ["SER", "Aug", "Oct"] else "g"
    out = []
    for tag, v in js.items():
        c = np.array(v["center"])
        name = k + tag
        try:
            f = fetch(
                "legacy/" + name + ".fits",
                "https://www.legacysurvey.org/viewer/fits-cutout",
                params=dict(
                    ra="%.7f" % c[0],
                    dec="%.7f" % c[1],
                    layer="ls-dr10",
                    pixscale=0.262,
                    bands=b,
                    size=256,
                ),
                timeout=75,
            )
            a, h = fits.getdata(f, header=True)
            w = WCS(h).celestial
            x, y = xy(w, c, sh).T.copy()
            im = np.ascontiguousarray(a.squeeze(), dtype=np.float32)
            flux, err, flag = sep.sum_circle(
                im, x.copy(), y.copy(), 1 / 0.262, bkgann=(2 / 0.262, 3 / 0.262)
            )
            good = (flag == 0) & np.isfinite(flux)
            ref = flux[1:][good[1:]]
            val = (flux[0] - np.median(ref)) / mad(ref)
            out.append(
                dict(
                    key=name,
                    center=c,
                    band=b,
                    score=val,
                    n=len(ref),
                    tail=(1 + np.sum(ref >= flux[0])) / (1 + len(ref)),
                )
            )
            print(name, val, flush=True)
        except Exception as e:
            print(name, str(e)[:90], flush=True)
            out.append(dict(key=name, error=str(e)[:110]))
    return out


if __name__ == "__main__":
    footprint()
    out = []
    for t in ["SER", "SEG", "Aug", "Nov18", "Oct", "Nov"]:
        out.extend(sky(t))
        save("static", clean(out))
