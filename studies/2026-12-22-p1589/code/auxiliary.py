"""Reserve P5 and 2025 visits. Neither is used to fit or validate the orbit."""

from noir import *
from fit import track
from stack import mad, scale, at, gf


def jobs():
    rows = sorted(
        load(O / "window_train.json")["rows"], key=lambda a: a["archive_filename"]
    )
    pick = {
        r["dateobs_center"]: r
        for r in rows
        if r["nom"] < 1.1
        and (
            r["caldat"] == "2025-06-02"
            or (
                r["proposal"] == settings["exclude"]
                and (r["OBJECT"] == "P5_stripe" or r["ifilter"][0] in "gz")
            )
        )
    }
    visits = [pick[k] for k in sorted(pick)]
    assert len(visits) == 26
    return visits


def prepare():
    data = jobs()
    early = data[:-4]
    q = dict(
        COMMAND="'2013 SE106;'",
        CENTER="'W84'",
        EPHEM_TYPE="OBSERVER",
        QUANTITIES="'1,9,36'",
        CSV_FORMAT="YES",
        ANG_FORMAT="DEG",
        EXTRA_PREC="YES",
        TLIST=" ".join(f"{r['mjd']+2400000.5:.9f}" for r in early),
    )
    ctrl = horizons(q, W, "SE106_P5")
    assert len(ctrl) == len(early)
    out = {}
    for tag, rows in [
        (
            "control",
            [dict(r, sky=[float(c[3]), float(c[4])]) for r, c in zip(early, ctrl)],
        ),
        ("target", data),
    ]:
        out[tag] = []
        for r in Pool(5).map(download, rows):
            out[tag].append(r)
            dump(O / "aux_jobs.json", out)


def measure():
    data = load(O / "aux_jobs.json")
    rng = np.random.default_rng(5892027)
    phi = rng.uniform(0, 2 * np.pi, 3000)
    offset = np.vstack(
        [
            [0.0, 0.0],
            np.sqrt(rng.uniform(25, 70**2, len(phi)))[:, None]
            * np.c_[np.cos(phi), np.sin(phi)],
        ]
    )
    out = {}
    for tag, rows in data.items():
        result = {}
        for b in "rzg":
            scores = []
            for r in rows:
                if r["ifilter"][0] != b or r["caldat"] > "2024":
                    continue
                v = np.full(len(offset), np.nan)
                for f in r.get("files", []):
                    with fits.open(W / f) as hd:
                        h = hd[1].header
                        w = WCS(h).celestial
                        jd = (
                            Time(hd[0].header["DATE-OBS"]).jd
                            + float(hd[0].header["EXPTIME"]) / 172800
                        )
                        c = (
                            np.array(r["sky"])
                            if tag == "control"
                            else track(Time([jd], format="jd"), W84)(
                                load(O / "fit_link.json")["p"]
                            )[0]
                        )
                        x, y = w.all_world2pix(c + offset / scale(c), 0).T
                        i, j = max(0, int(x[0]) - 365), max(0, int(y[0]) - 365)
                        a = hd[1].section[j : j + 730, i : i + 730].astype("f")
                        if not a.size:
                            continue
                        sig = np.clip(h.get("FWHM", 4), 3, 9) / 2.355
                        a -= np.nanmedian(a)
                        z = gf(a, sig) - gf(a, 14)
                        values = at(z, [y - j, x - i], order=1, cval=np.nan)
                        values = (values - np.nanmedian(values[1:])) / mad(values[1:])
                        np.copyto(v, values, where=np.isnan(v))
                if np.isfinite(v[0]):
                    scores.append(v)
            if not scores:
                result[b] = dict(n=0)
                continue
            z = np.mean(scores, 0)
            z = (z - np.nanmedian(z[1:])) / mad(z[1:])
            good = z[1:][np.isfinite(z[1:])][:500]
            result[b] = dict(
                n=len(scores),
                per_frame=np.array(scores)[:, 0],
                score=z[0],
                n_blank=len(good),
                fraction=(1 + sum(good >= z[0])) / (len(good) + 1),
                blanks=good,
            )
            print(tag, b, len(scores), z[0], len(good), sum(good >= z[0]), flush=True)
        out[tag] = result
    dump(O / "aux_phot.json", out)
    dump(O / "jobs_late.json", data["target"][-4:])


if __name__ == "__main__":
    if cmd[0] == "get":
        prepare()
    else:
        measure()
