from forced import *
from pan import F51


def ps(control):
    prefix = Path(
        os.environ.get("ERIS_CACHE", str(cache.parent / "p1589/audit/requests"))
    )
    if control:
        js = load(here.parent / "2026-12-22-p1589-audit/results/ps1_control_test.json")[
            "rows"
        ]
        js = [dict(r, local="ps/" + Path(r["file"]).name) for r in js]
    else:
        v = load(R / "eris.json")["groups"]["red"]
        assert v["score"] >= 7 and v["peak_distance"] <= 0.6
        js = load(R / "pan_files.json")
    seen = set()
    rows = []
    vals = []
    ims = []
    bad = []
    for j in js:
        if "error" in j:
            bad.append([j["file"], "download"])
            continue
        f = (prefix if control else W) / j["local"]
        a, h = fits.getdata(f, header=True)
        mid = (
            Time(h["MJD-OBS"], format="mjd", scale=h["TIMESYS"].lower()).utc.mjd
            + h["EXPTIME"] / 172800.0
        )
        if round(mid * 86400) in seen:
            bad.append([j["file"], "repeat"])
            continue
        seen.add(round(mid * 86400))
        if control:
            assert abs(mid - j["mjd"]) < 1e-7
            c = j["center"]
            alt = []
        else:
            cc = coords(mid, F51)[:, 0]
            c = cc[0]
            alt = cc[1:]
        zp = h.get("FPA.ZP", 0)
        resp = (
            h["EXPTIME"] * 10 ** (0.4 * (zp - config["r"] - config["color"][j["band"]]))
            if 15 < zp < 35
            else 0.0
        )
        sig = np.clip(h.get("CHIP.SEEING", 5.0), 3.0, 9.0) / 2.355
        z = eval_one(a.astype("f"), WCS(h).celestial, c, alt, sig, resp)
        if isinstance(z, str):
            bad.append([j["file"], z])
            continue
        q, v, im = z
        vals.append(v)
        ims.append(im)
        rows.append(
            dict(
                q,
                file=j["file"],
                mid=mid,
                band=j["band"],
                sig=sig,
                zp=zp,
                center=c,
                sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
        )
    split = (
        np.arange(len(rows)) < len(rows) // 2
        if control
        else np.array([r["mid"] < Time("2012-01-01").mjd for r in rows])
    )
    run_test("eris" if control else "pan_result", rows, vals, ims, bad, split, control)


if __name__ == "__main__":
    if "view" in cmd:
        plot("eris", "PS1   /   Eris")
        plot("pan_result", "PS1   /   P1-599")
    else:
        ps("control" in cmd)
